#!/usr/bin/env python3
"""Stage10X: attained-error feasibility and a BF-blind physical mixed prototype.
Uses 10D native probes, 10J actual forcing, and verified 9R BF data.
No new time integration; never writes production files or fits production coefficients to BF."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import lstsq, svd, block_diag, qr, eigh
from scipy.optimize import brentq
from threadpoolctl import threadpool_limits
import Stage10A as a
import Stage10E as e
import Stage10G as g
import Stage10C as tc
import NekPhysalis_stage9V_verify_32 as verify

def rms(x): return float(np.linalg.norm(x))
def ls(A,b,rtol=1e-12):
    cn=np.linalg.norm(A,axis=0)
    keep=cn>max(float(cn.max(initial=0))*1e-14,1e-30)
    x=np.zeros(A.shape[1])
    if not keep.any():
        return x,dict(rank=0,cols=A.shape[1],rows=A.shape[0],condition_retained=None,smallest=None,cutoff=rtol,zero_columns=int((~keep).sum()))
    scale=1/cn[keep]
    xx,_,rank,s=lstsq(A[:,keep]*scale,b,cond=rtol,lapack_driver="gelsd")
    x[keep]=scale*xx
    return x,dict(rank=int(rank),cols=A.shape[1],rows=A.shape[0],condition_retained=float(s[0]/s[rank-1]) if rank else None,smallest=float(s[-1]),cutoff=rtol,zero_columns=int((~keep).sum()))
def constrained(T,y,E,b):
    # SVD on equilibrated equality system. Exact affine constraints up to tolerance.
    A=E@T; rhs=b-E@y
    scale=1/np.maximum(np.linalg.norm(A,axis=1),1e-30)
    U,s,V=svd(scale[:,None]*A,full_matrices=True)
    k=int(np.sum(s>s[0]*1e-12)) if len(s) and s[0]>0 else 0
    dx=V[:k].T@((U[:,:k].T@(scale*rhs))/s[:k])
    yy=y+T@dx
    err=rms(scale*(E@yy-b))/max(rms(scale*rhs),1.)
    return T@V[k:].T,yy,dict(rank=k,rows=len(rhs),relative_scaled_residual=err)
def metric_mats(P,bf):
    n=P.n; mu,w,wall=[bf[k] for k in ('mu','w','wall')]
    r=np.sqrt(1-mu*mu); B,Z,R=P.sample(np.eye(n),mu,r)
    zero=np.zeros_like(B); cat=lambda x,y,z:np.hstack((x,y,z))
    cent=lambda x:x-np.average(x,axis=0,weights=w)
    zz=2*a.NU/a.A*Z; rr=2*a.NU/a.A*R
    sr_u=a.NU/a.A*R; sr_r=a.NU/a.A*Z
    m=mu[:,None]; h=r[:,None]
    shear=cat(-h*(m*zz+h*sr_u)+m*m*sr_u,-h*h*sr_r+m*(m*sr_r+h*rr),zero)
    nt=cat(m*m*zz+2*m*h*sr_u,2*m*h*sr_r+h*h*rr,-cent(B))
    ref,_=a.sp.wall_values(wall,mu,w/w.sum())
    sw=np.sqrt(w/w.sum())
    out={}
    def add(key,A,b,weight,goal):
        out[key]=(weight[:,None]*A/goal,weight*b/goal,goal)
    add('Un',cat(m*B,h*B,zero),np.zeros(len(mu)),sw,1e-4)
    add('Ut',cat(-h*B,m*B,zero),np.zeros(len(mu)),sw,1e-4)
    add('pressure',cat(zero,zero,cent(B)),cent(ref[:,2]),sw,.01*rms(sw*cent(ref[:,2])))
    trgoal=.01*rms(np.r_[sw*ref[:,3],sw*ref[:,4]])
    add('traction',np.vstack((shear,nt)),np.r_[ref[:,3],ref[:,4]],np.tile(sw,2),trgoal)
    grid,data,valid=[bf[k] for k in ('grid','data','valid')]
    inside=(abs(grid[:,0])<=2)&(grid[:,1]<=2)
    sel=valid&inside&(grid[:,3]==1)
    assert np.count_nonzero(sel)==np.count_nonzero(valid&(grid[:,3]==1)), "near-wall grid not fully covered"
    B=P.sample(np.eye(n),*grid[sel,:2].T)[0]; z=np.zeros_like(B)
    sw=np.sqrt(grid[sel,2]/grid[sel,2].sum())
    b=data[sel,:2].T.ravel()
    add('near_wall',np.vstack((cat(B,z,z),cat(z,B,z))),b,np.tile(sw,2),.005*rms(np.tile(sw,2)*b))
    return out,int(sel.sum())
def evaluate(M,y):
    return {k:rms(A@y-b) for k,(A,b,_) in M.items()}
def fit(M,T,y):
    A=np.vstack([v[0]@T for v in M.values()]); b=np.concatenate([v[1]-v[0]@y for v in M.values()])
    x,info=ls(A,b)
    state=y+T@x; vals=evaluate(M,state)
    rr=A@x-b
    # A residual orthogonal to the column space yields a dual lower bound on ||Ax-b||.
    # Numerical certificate only; rank cutoff and conditioning are reported.
    info.update(normal_equation_relative=rms(A.T@rr)/max(np.linalg.norm(A)*rms(rr),1e-30),
                rms_budget_lower_bound_estimate=rms(rr)/np.sqrt(len(M)),
                max_budget_at_LS_solution=max(vals.values()))
    return state,dict(metrics_over_goal=vals,least_squares=info,max_abs_velocity=float(np.max(abs(state[:2*(len(state)//3)]))),max_abs_pressure=float(np.max(abs(state[2*(len(state)//3):]))))
def bounded_fit(M,T,y,base, budgets=(0.1,1.,10.)):
    """Bound ||state-base||_2/sqrt(3*n) with velocity scale 1 m/s, pressure 1 Pa.
    For any dual z, ||b-Ax|| >= (z.b-R||A.T z||)/||z||. This holds
    even if the computed ridge solution is not optimal (up to FP rounding).
    The budgets are diagnostic bounds, not production coefficients."""
    if T.shape[1]:
        Q,R,piv=qr(T,mode="economic",pivoting=True)
        dd=np.abs(np.diag(R)); rank=int(np.sum(dd>dd[0]*1e-13))
        if rank!=T.shape[1]:raise RuntimeError("affine parameterization rank loss")
        Q=Q[:,:rank]
    else:Q=T
    yy=y+Q@(Q.T@(base-y))
    off=rms(yy-base)
    A=np.vstack([v[0]@Q for v in M.values()])
    b=np.concatenate([v[1]-v[0]@yy for v in M.values()])
    if Q.shape[1]:
        H=A.T@A; g0=A.T@b
        lam,V=eigh((H+H.T)/2)
        lam=np.maximum(lam,0.)
        g1=V.T@g0
        def delta(t):return V@(g1/(lam+t))
    results={}
    for budget in budgets:
        rad=budget*np.sqrt(len(base))
        if off>rad:
            results[str(budget)]={"affine_space_outside_budget":True,"minimum_RMS_shift":off/np.sqrt(len(base))}
            continue
        R0=np.sqrt(max(0,rad*rad-off*off))
        if not Q.shape[1] or R0<=1e-15:x=np.zeros(Q.shape[1])
        else:
            lo=max(lam[-1]*1e-16,1e-18)
            hi=max(lam[-1],1.)
            if rms(delta(lo))<=R0:x=delta(lo)
            else:
                while rms(delta(hi))>R0:hi*=10
                t=np.exp(brentq(lambda t:rms(delta(np.exp(t)))-R0,np.log(lo),np.log(hi),xtol=1e-12))
                x=delta(t)
            # Guard the primal radius against numerical root error.
            if rms(x)>R0:x*=R0/rms(x)
        state=yy+Q@x
        z=b-A@x; nz=rms(z)
        bound=max(0.,(float(b@z)-R0*rms(A.T@z))/max(nz,1e-30))/np.sqrt(len(M))
        result={"dual_lower_bound_on_max_goal_ratio":bound,
                "max_goal_ratio_candidate":max(evaluate(M,state).values()),
                "metrics_over_goal":evaluate(M,state),
                "normalized_RMS_state_shift":rms(state-base)/np.sqrt(len(base)),
                "max_abs_velocity":float(np.max(abs(state[:2*(len(state)//3)]))),
                "max_abs_pressure":float(np.max(abs(state[2*(len(state)//3):])))}
        results[str(budget)]=result
    return results

def run(args):
    verified=verify.verify_base(args.base)
    P=a.Patch(); n=P.n; N=P.assemble('native',9)
    fields,_,_,mask,cage,q,w,Dn,GT,source=e.audit_source(args.d,P,N)
    data=g.read_capture(args.capture,P,N,Dn,GT)
    act=data[20000]; base=act['base']; c=act['coeff']; y=e.flat(base)
    actual=a.sp.Field(args.base/'P8_HARMONIC_HN5_DIV_TARGET'/'set0.f00002')
    vals=actual.affine_sample(P.xy)[:,:3]
    # pressure gauge can differ between archived diagnostics; align only constant.
    diff=vals-base; diff[:,2]-=np.mean(diff[:,2])
    assert np.max(abs(diff))<1e-8, '10J vs 9R patch mismatch'
    with np.load(args.base/'bf_reference_t0p4.npz') as bf: M,ns=metric_mats(P,bf)
    out=dict(scope=__doc__,steps=0,threads=args.threads,source=source,capture_audit=act['audit'],
             patch_N=n,near_wall_samples=ns,checkpoint_patch_max=float(np.max(abs(diff))),baseline=evaluate(M,y),cases={},prototype={})
    args.out.mkdir(parents=True,exist_ok=False)
    X=e.extraction_matrix(P,q,w)
    fixed,ip,iv=e.fixed_indices(P,mask)
    assert np.array_equal(fixed,act['fixed'])
    outer=np.c_[P.outer,P.outer|P.axis,P.outer]
    ext=outer.copy(); ext[:,:2]|=fixed[:,:2]&~P.inside[:,None]
    # coefficient response columns only at constrained values; gauge anchor on old cage.
    lift=np.column_stack([e.flat(f) for f in fields[:10]])/100
    lift[np.r_[P.outer,P.outer,P.outer]]=0
    mass=np.diag(N['M'])
    lift[2*n:]-=np.average(lift[2*n:][cage],axis=0,weights=mass[cage])
    lift[2*n:][P.outer]=0
    lift[n:2*n][P.axis]=0
    def space(f,live):
        ff=e.flat(f); free=np.flatnonzero(~ff)
        T=np.eye(3*n)[:,free]
        if live:
            L=lift.copy();L[~ff]=0
            T=np.c_[T,100*L]
            # X(y+Tz) = c+100*dc; use explicit coefficient delta in parameter coordinates.
            E=X@T; E[:,-10:]-=100*np.eye(10)
            U,s,V=svd(E,full_matrices=True); rank=int(np.sum(s>s[0]*1e-12))
            delta=V[:rank].T@((U[:,:rank].T@(c-X@y))/s[:rank])
            yy=y+T@delta
            return T@V[rank:].T,yy,dict(extraction_rank=rank,closure=rms(E@delta-(c-X@y)))
        return T,y.copy(),{}
    def checks(state):
        vals=e.unflat(state,n)
        v=e.flat(vals[:,:2])
        mm=mass[ip]
        md=lambda op:float(np.sqrt(np.sum((op@v)[ip]**2/mm)/mm.sum())/a.A)
        mu=np.cos(np.linspace(1e-8,np.pi-1e-8,4097));r=np.sqrt(1-mu*mu)
        u=P.sample(vals,mu,r)[0]
        return {"native_OPDIV_s_inv":md(Dn),"native_CDTP_s_inv":md(GT),
                "dense_max_Un":float(np.max(abs(mu*u[:,0]+r*u[:,1]))),
                "dense_max_Ut":float(np.max(abs(-r*u[:,0]+mu*u[:,1])))}
    out['baseline_checks']=checks(y)
    def store(label,T,yy,extra):
        if args.bounded_only:
            r=dict(extra);state=yy
        else:
            state,r=fit(M,T,yy);r.update(extra)
        r['bounded']=bounded_fit(M,T,yy,y)
        print(label,'bounded',[(k,v.get('dual_lower_bound_on_max_goal_ratio')) for k,v in r['bounded'].items()],flush=True)
        r['free_coordinates']=T.shape[1];r['affine_origin_checks' if args.bounded_only else 'checks']=checks(state)
        out['cases'][label]=r
        if not args.bounded_only: np.savez_compressed(args.out/f'{label}.npz',xy=P.xy,field=e.unflat(state,n))
        a.dump(args.out/'report.json',out)
        if not args.bounded_only: print(label,r['metrics_over_goal'],r['least_squares']['rms_budget_lower_bound_estimate'],flush=True)
    allfree=np.zeros((n,3),bool);allfree[:,1]=P.axis
    for name,f,live in ([] if args.prototype_only else [('A_FREE_PATCH',allfree,False),('B_FIXED_OUTER',outer,False),
                         ('C_9R_FIXED_CAGE',fixed,False),('D_9R_LIVE_MATCH',fixed,True),
                         ('E_RELEASE_INTERIOR_LIVE',ext,True)]):
        T,yy,extra=space(f,live);store(name,T,yy,extra)
    # Native frozen momentum increments, then native pressure increments:
    H=block_diag(g.ALPHA*N['M']+g.KAPPA*N['K'],g.ALPHA*N['M']+g.KAPPA*(N['K']+N['R']))
    G=np.vstack((N['Gz'],N['Gr']))
    mom=np.c_[H,G][iv]
    pp=np.c_[np.zeros((n,2*n)),N['K']][ip]
    T,yy,extra=space(fixed,True)
    for name,E in ([] if args.prototype_only else [('F_NATIVE_MOMENTUM',mom),('G_NATIVE_SPLIT',np.vstack((mom,pp)))]):
        TT,yyy,cert=constrained(T,yy,E,E@y)
        store(name,TT,yyy,dict(extra,equations=cert))
    # BF-blind candidate: physical stress weak form, original exterior velocity cage,
    # all interior velocity/pressure target prescriptions released, frozen outer values.
    # The original coefficient condition is included algebraically. No independent wall trace.
    C=P.assemble('fluid',args.order); D=tc.div_matrix(P,'fluid',args.order)
    K=np.zeros((2*n,2*n)); F=np.zeros(2*n)
    for el,z,r,wt,B,Z,R,rat in P.parts('fluid',args.order):
        ids=el['ids']; v=np.r_[ids,n+ids];W=wt[:,None]
        m=B.T@(W*B);zz=2*Z.T@(W*Z)+R.T@(W*R)
        rr=Z.T@(W*Z)+2*R.T@(W*R)+2*rat.T@(W*rat)
        zr=R.T@(W*Z)
        K[np.ix_(v,v)]+=g.KAPPA*np.block([[zz,zr],[zr.T,rr]])+g.ALPHA*block_diag(m,m)
        ff=B@act['forces'][el['i'],el['j']]
        F[v]+=np.r_[B.T@(wt*ff[:,0]),B.T@(wt*ff[:,1])]
    # Physical wall outward from fluid = -particle normal.
    mu,r,wt=P.wall(max(96,2*args.order))
    def traction(c):
        val,dz,dr=a.exact(mu,r,c); sh=dr[:,0]+dz[:,1]
        tr=np.c_[g.KAPPA*(2*mu*dz[:,0]+r*sh)-mu*val[:,2],
                 g.KAPPA*(mu*sh+2*r*dr[:,1])-r*val[:,2]]
        return -e.flat(P.flux(mu,r,wt,tr))
    shift=np.average(base[:,2][cage]-(np.tensordot(c/100,fields[:10],axes=1))[:,2][cage],weights=mass[cage])
    # consistent constant pressure shift in boundary traction; do not use BF.
    F+=e.flat(P.flux(mu,r,wt,shift*np.c_[mu,r]))
    L=np.block([[K,-D.T],[D,np.zeros((n,n))]])
    loads=np.column_stack([np.r_[traction(np.eye(10)[j]),np.zeros(n)] for j in range(10)])
    # live coefficient: c=X state, hence traction load is linear in state.
    L-=loads@X
    rhs=np.r_[F,np.zeros(n)]
    def physical_div(state):
        v=e.unflat(state,n);ss=0.;ww=0.
        for el,z,r,w,B,Z,R,rat in P.parts("fluid",max(24,args.order)):
            ids=el["ids"]
            d=(Z@v[ids,0]+(R+rat)@v[ids,1])/a.A
            ss+=float(w@(d*d));ww+=float(w.sum())
        return float(np.sqrt(ss/ww))
    out['baseline_physical_div_s_inv']=physical_div(y)
    for name,f in ([] if args.prototype_only else [('P0_KEEP_INTERIOR',fixed),('P1_RELEASE_INTERIOR',ext)]):
        # construct y = fixed actual target + lift*(X y-c) for fixed analytical nodes.
        ff=e.flat(f);free=np.flatnonzero(~ff);T,yy,ex=space(f,True)
        # solve original free test rows (same trial unknown count after matching).
        mat=L[free]@T; b=rhs[free]-L[free]@yy
        rows=1/np.maximum(np.linalg.norm(mat,axis=1),1e-30)
        dx,info=ls(rows[:,None]*mat,rows*b)
        state=yy+T@dx
        err=rms(rows*(L[free]@state-rhs[free]))/max(rms(rows*b),1e-30)
        metrics=evaluate(M,state)
        out['prototype'][name]=dict(metrics_over_goal=metrics,linear=info,relative_scaled_equation_residual=err,
             max_abs_velocity=float(np.max(abs(state[:2*n]))),max_abs_pressure=float(np.max(abs(state[2*n:]))),
             coefficient_relative_shift=rms(X@state-c)/rms(c),checks=checks(state),physical_div_s_inv=physical_div(state),pass_gate=False,
             note='BF used only after equation solve; frozen history and outer patch; no production promotion')
        np.savez_compressed(args.out/f'{name}.npz',xy=P.xy,field=e.unflat(state,n),coeff=X@state)
        print(name,out['prototype'][name],flush=True)
        a.dump(args.out/'report.json',out)
    # New modification: energy-minimal extension of the *residual*, not a
    # coefficient-only ghost map. Eliminate fictitious DOFs before assembly of
    # the reduced mixed problem; use identical trial/test extension.
    S=P.assemble("solid",args.order)
    def extend(K,axis):
        I=np.flatnonzero(P.inside&~axis); O=np.flatnonzero(~P.inside&~axis)
        E=np.zeros((n,len(O)));E[O,np.arange(len(O))]=1.
        A0=K[np.ix_(I,I)];B0=K[np.ix_(I,O)]
        sc=1/np.sqrt(np.diag(A0));B=sc[:,None]*A0*sc[None,:]
        eig=eigh((B+B.T)/2,eigvals_only=True)
        if eig[0]<=eig[-1]*1e-12:raise RuntimeError("solid extension ill-conditioned")
        E[I]=sc[:,None]*np.linalg.solve(B,-sc[:,None]*B0)
        err=rms((K@E)[I])/max(rms(B0),1e-30)
        return E,O,{"interior":len(I),"exterior":len(O),"condition":float(eig[-1]/eig[0]),"stationarity_relative":err}
    maps=[];indices=[];ext_audit=[]
    for K0,ax in ((S["K"],np.zeros(n,bool)),(S["K"]+S["R"],P.axis),(S["K"],np.zeros(n,bool))):
        E0,O,ea=extend(K0,ax);maps.append(E0);indices.append(O+len(indices)*n);ext_audit.append(ea)
    Eall=block_diag(*maps);ids=np.concatenate(indices)
    outmask=np.r_[P.outer,P.outer,P.outer][ids]
    cagefix=e.flat(ext)[ids]&~outmask
    R=Eall[:,~(outmask|cagefix)]
    Ro=Eall[:,outmask];outerids=ids[outmask]
    ell=np.column_stack([e.flat(f) for f in fields[:10]])/100
    ell[n:2*n][P.axis]=0.
    # Constant gauge shift is anchored to the actual captured field.
    const=np.r_[np.zeros(2*n),np.full(n,shift)]
    offset=const+Ro@(y[outerids]-const[outerids])
    ell=ell-Ro@ell[outerids]
    # Scale coefficient coordinates by 100 (not a tunable weight).
    LC=100*ell
    T=np.c_[R,LC]
    mat=np.vstack((R.T@L@T,np.c_[X@R,X@LC-100*np.eye(10)]))
    b=np.r_[R.T@(rhs-L@offset),-X@offset]
    row=1/np.maximum(np.linalg.norm(mat,axis=1),1e-30)
    sol,info=ls(row[:,None]*mat,row*b)
    state=offset+T@sol
    cc=100*sol[-10:]
    check=checks(state);metrics=evaluate(M,state);pd=physical_div(state)
    residual=rms(row*(mat@sol-b))/max(rms(row*b),1e-30)
    # Compare actual exterior cage with independently evaluated Lamb function.
    vv=e.unflat(state,n)
    msk=ext[:,:2]&~outer[:,:2]
    ex=np.zeros((n,2))
    sel=~P.inside
    ex[sel]=a.exact(*P.xy[sel].T,cc)[0][:,:2]
    cage_error=float(np.max(abs((vv[:,:2]-ex)[msk])))
    rec={"metrics_over_goal":metrics,"extension_audit":ext_audit,"linear":info,
         "relative_scaled_equation_residual":residual,"coefficient_matching_relative":rms(X@state-cc)/max(rms(cc),1e-30),
         "coefficient_relative_shift":rms(cc-c)/rms(c),"checks":check,"physical_div_s_inv":pd,
         "outer_error":float(np.max(abs(state[outerids]-y[outerids]))),"cage_error":cage_error,
         "max_abs_velocity":float(np.max(abs(state[:2*n]))),"max_abs_pressure":float(np.max(abs(state[2*n:]))),
         "pass_gate":False,"note":"BF-blind frozen physical mixed solve with Galerkin residual extension; no global CFD"}
    out['prototype']['P2_ENERGY_EXTENSION']=rec
    for record in out['prototype'].values():
        ck=record['checks']
        record['local_screen_pass']=bool(
            max(record['metrics_over_goal'].values())<=1. and
            record['linear']['rank']==record['linear']['cols'] and
            record['relative_scaled_equation_residual']<=1e-8 and
            ck['dense_max_Un']<=1e-3 and ck['dense_max_Ut']<=1e-3 and
            ck['native_OPDIV_s_inv']<=out['baseline_checks']['native_OPDIV_s_inv'] and
            ck['native_CDTP_s_inv']<=out['baseline_checks']['native_CDTP_s_inv'] and
            record['physical_div_s_inv']<=out['baseline_physical_div_s_inv'])
    out['decision']='LOCAL_SCREEN_ONLY' if any(r['local_screen_pass'] for r in out['prototype'].values()) else 'STOP_NO_CFD_CANDIDATE'
    out['production_ready']=False
    np.savez_compressed(args.out/'P2_ENERGY_EXTENSION.npz',xy=P.xy,field=vv,coeff=cc)
    print('P2_ENERGY_EXTENSION',rec,flush=True)
    a.dump(args.out/'report.json',out)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('base','d','capture','out'):ap.add_argument('--'+k,type=Path,required=True)
    ap.add_argument('--bounded-only',action='store_true');ap.add_argument('--prototype-only',action='store_true');ap.add_argument('--threads',type=int,default=32);ap.add_argument('--order',type=int,default=48)
    args=ap.parse_args()
    with threadpool_limits(limits=args.threads):run(args)
