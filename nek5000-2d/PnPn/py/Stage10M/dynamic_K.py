"""Local defect evolution on recorded 9R trajectory, then frozen reference.
No wall trace objective, BF fitting, production overwrite, or global CFD.
Native BDF perturbation exact; AB convection perturbation is collocated surrogate.
Pressure variant imposes selected native volume PPE rows with frozen global terms.
"""
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve,solve_triangular
from scipy.sparse import coo_matrix,csr_matrix
import Stage10A as a
import Stage10E as e

def evolve(args,L):
    P,N,GT,Dn=L["P"],L["N"],L["GT"],L["Dn"]
    A=L["A"];n=P.n;nv=L["nv"];free,fi,iv,ip=L["free"],L["fi"],L["iv"],L["ip"]
    X,Z,B,lift,shift=L["X"],L["Z"],L["B"],L["lift"],L["shift"]
    mass=L["mass"]; cage=L["cage"];q,w=L["q"],L["w"]
    lift_base=B.copy();lift_base[np.r_[P.outer,P.outer,P.outer]]=0
    shift_base=-np.average(lift_base[2*n:][cage],axis=0,weights=mass[cage])
    lift_base[2*n:][P.inside]+=shift_base
    vd=L["voldata"];weak=L["weak_on"];ss=L["strong_scale"];ws=L["weak_scale"]
    base_rows=L["base_nrows"];data=L["actualdata"]
    alpha=L["alpha"];kappa=a.NU/a.A
    beta=args.beta;dtstar=a.DT/a.A
    hist=np.loadtxt(args.capture/"tb_rhs_history.dat")
    raw=np.vstack([np.loadtxt(f,ndmin=2) for f in sorted(args.capture.glob("tg_vector_rank*.dat")) if f.stat().st_size])
    h,rawcoef,com,last,rec=a.sp.coefficient_history(args.capture)
    e.req(last==40000 and e.mx(h[:,3]-beta)<1e-12,"baseline beta mismatch")
    # Element-local load ordering matches J's voldata; local nodal values
    # are acceleration multiplied by radius a (dimensionless z/a,r/a).
    ne=len(vd);nl=81*ne;nf=2*nl
    elids=[];locm=[];locDz=[];locDr=[];key_to_raw={}
    rows=raw[raw[:,0]==20000]
    mglobal=np.zeros(n)
    for k,(el,*_) in enumerate(vd):
        ids=el["ids"];elids.append(ids)
        dist,idx=P.tree.query(rows[:,5:7]/a.A)
        for eid in np.unique(rows[:,1]):
            y=rows[rows[:,1]==eid];dd,ii=P.tree.query(y[:,5:7]/a.A)
            if len(y)==81 and set(ii)==set(ids):
                order=np.argsort(ii);y=y[order];e.req(np.array_equal(ii[order],ids),"raw order")
                key_to_raw[k]=(eid,order)
                locm.append(y[:,7]/a.A**3);mglobal[ids]=1/(y[:,8]*a.A**3)
                break
        else: raise RuntimeError("element mapping")
        _,dz,dr=P.basis(el,*P.xy[ids].T);locDz.append(dz);locDr.append(dr)
    e.req(np.all(mglobal>0),"mass")
    e.req(e.rel(mglobal[~P.outer],mass[~P.outer])<1e-10,"global interior mass")
    # Linear map from element-local forcing to strong + weak residual RHS.
    # Precompute projected map; no large quadrature arrays per time step.
    rr=[];cc=[];vv=[];weakmap=np.zeros((2*n,nf));pos=0
    for k,(el,z,r,wt,Bb,DZ,DR) in enumerate(vd):
        nn=len(wt);ids=el["ids"];j=np.arange(81)+81*k
        mat=ss*np.sqrt(wt)[:,None]*Bb
        if ss:
            for comp in range(2):
                rr.append(np.repeat(np.arange(nn)+pos+comp*nn,81))
                cc.append(np.tile(j+comp*nl,nn));vv.append(mat.ravel())
        if weak:
            m=Bb.T@(wt[:,None]*Bb)
            weakmap[np.ix_(ids,j)]+=m
            weakmap[np.ix_(n+ids,nl+j)]+=m
        pos+=3*nn
    if weak:
        wm=ws*solve_triangular(L["LL"],weakmap[iv],lower=True)
        ri,ci=np.nonzero(wm);rr.append(ri+base_rows);cc.append(ci);vv.append(wm[ri,ci])
    Fmap=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(A.shape[0],nf)).tocsr()
    def pack(f):return np.r_[f[:,:,0].ravel(),f[:,:,1].ravel()]
    def unpack(f):return np.stack([f[:nl].reshape(ne,81),f[nl:].reshape(ne,81)],axis=-1)
    def gather(f):
        s=np.zeros((n,2))
        for k,ids in enumerate(elids):np.add.at(s,ids,locm[k][:,None]*f[k])
        return e.flat(s)
    def base_force(act):return np.array([act["forces"][(el["i"],el["j"])] for el,*_ in vd])
    # Actual BDF history reconstruction at every captured contiguous pair.
    # Captured tbf6-tbf5 is the BDF contribution before the pressure projection.
    bdf_checks={}; conv_checks={}
    def capture_elements(step):
        x=raw[raw[:,0]==step]
        return [x[x[:,1]==eid][order] for eid,order in key_to_raw.values()]
    def conv(v):
        return np.array([v[ids,0,None]*(dz@v[ids])+v[ids,1,None]*(dr@v[ids])
                         for ids,dz,dr in zip(elids,locDz,locDr)])
    for st in (20000,20001,20002,40000):
        vals=capture_elements(st)
        bdf=np.array([(y[:,21:23]-y[:,19:21])*a.A/y[:,7,None] for y in vals])
        prev=data[st-1]["base"][:,:2];older=data[st-2]["base"][:,:2]
        expected=np.array([(2*prev[ids]-.5*older[ids])/dtstar for ids in elids])
        bdf_checks[str(st)]=e.rel(expected,bdf)
        captured=np.array([-(y[:,15:17]-y[:,13:15])*a.A/y[:,7,None] for y in vals])
        conv_checks[str(st)]=e.rel(conv(prev),captured)
    e.req(max(bdf_checks.values())<1e-8,"BDF history replay failed")
    # Patch differential curl-curl response with global assembled mass
    # on outer nodes (zero external velocity perturbation). Pressure
    # companion restricted to strict cut-element interior pressure rows.
    Cz=N["Gz"]/mglobal[:,None]; Cr=N["Gr"]/mglobal[:,None]
    radius=P.xy[:,1];axis=P.axis
    Ctheta=np.c_[-Cr,Cz];Ctheta[axis]=0
    ratio=np.zeros((n,n));ii=np.flatnonzero(~axis);ratio[ii,ii]=1/radius[ii];ratio[axis]=Cr[axis]
    curl=np.vstack([(Cr+ratio)@Ctheta,-Cz@Ctheta]);curl[n+np.flatnonzero(axis)]=0
    strict=np.zeros(n,bool);cutnodes=[]
    for el,*_ in vd:
        if not el["cut"]:continue
        ids=el["ids"];cutnodes.extend(ids);xy=P.xy[ids]
        strict[ids[(xy[:,0]>el["x"][0]+1e-10)&(xy[:,0]<el["x"][-1]-1e-10)&
                   (xy[:,1]>el["r"][0]+1e-10)&(xy[:,1]<el["r"][-1]-1e-10)]]=True
    safe=np.intersect1d(ip,np.flatnonzero(strict));e.req(len(safe)>0,"pressure rows")
    # Independent polynomial curlcurl test, vanishes with first derivative
    # on patch outer boundary; no fabricated A*x RHS.
    z,r=P.xy.T;Z0=(4-z*z)**2;R0=(4-r*r)**2
    dz0=-4*z*(4-z*z);dr0=-4*r*(4-r*r);drr=-16+12*r*r
    exactcurl=np.c_[-Z0*(drr-4*(4-r*r)),dz0*dr0]
    test=curl@e.flat(np.c_[Z0*R0,np.zeros(n)])
    cidx=np.unique(cutnodes);curl_err=e.rel(test[np.r_[cidx,n+cidx]],e.flat(exactcurl)[np.r_[cidx,n+cidx]])
    e.req(curl_err<1e-8,"local curlcurl polynomial check")
    # Fixed c within each solve, updated afterwards with original beta.
    # Direct normal equations use column scaling and Cholesky; report
    # stationarity and constraint residual, not just solver exit code.
    At=A[:,free].T.tocsr();H=(At@A[:,free]).toarray()
    scale=1/np.sqrt(np.diag(H));Hs=scale[:,None]*H*scale[None,:]
    factor=cho_factor(Hs,check_finite=True)
    AH=(At@A).tocsr();AF=(At@Fmap).tocsr()
    # Native companion: exact constraint on local strict interior rows;
    # nonlocal ORTHO, outer CBC and QTL variation are frozen.
    E=np.zeros((len(safe),nv));E[:,2*n:3*n]=N["K"][safe]
    Ef=E[:,free]
    if args.dynamic in ("pressure","pressure_div"):
        if args.dynamic=="pressure_div":
            Dsafe=np.zeros((len(safe),nv))
            Dsafe[:,:2*n]=L["Dphys"][safe]
            E=np.vstack([E,Dsafe]); Ef=E[:,free]
        Es=Ef*scale
        V=cho_solve(factor,Es.T);Q=Es@V;qc=cho_factor(Q)
    # Gauge constant is included identically in strong surface and weak load.
    def gauge_load(c, gauge):
        load=np.zeros(A.shape[0]);mu,rad,ww=P.wall(max(96,2*args.order))
        p=L["countvol"]+L["countface"]
        for el,*_ in vd:
            if not el["cut"]:continue
            ii=mu<0 if el["i"]==1 else mu>=0
            v=np.sqrt(np.tile(ww[ii],2))*(shift@c-gauge)*np.r_[mu[ii],rad[ii]]
            load[p:p+len(v)]=v;p+=len(v)
        if weak:
            wl=np.zeros(2*n)
            for ids,Bs,wt,z,r in L["weak_boundary"]:
                const=shift@c-gauge
                wl[ids]-=Bs.T@(wt*const*z);wl[n+ids]-=Bs.T@(wt*const*r)
            load[base_rows:]=ws*solve_triangular(L["LL"],wl[iv],lower=True)
        return load
    args.out.mkdir(parents=True,exist_ok=False)
    report={"scope":__doc__,"CFD_steps":0,"local_steps_per_window":args.steps,
            "mode":args.dynamic,"map":args.map_mode,"form":args.momentum_form,"threads":args.threads,"map_transition":args.transition,
            "quadrature":args.order,"bdf_history_replay":bdf_checks,"collocated_vs_captured_convection_relative":conv_checks,
            "curlcurl_polynomial_relative":curl_err,"pressure_companion_rows":safe.tolist(),
            "normal_equation_scaled_condition":float(np.linalg.cond(Hs)),"windows":{}}
    for begin,end in ((19998,20002),(39998,40000)):
        # Perturbation histories relative to recorded baseline; before first
        # step no perturbation. After end, constant reference is a surrogate.
        du=[np.zeros((n,2)) for _ in range(3)]
        dc=[np.zeros((ne,81,2)) for _ in range(3)]
        dcoef=np.zeros(10);results=[];selected={}
        for j in range(args.steps):
            st=begin+j;ref=min(st,end);act=data[ref];y0=e.flat(act["base"]);c0=act["coeff"]
            c=c0+dcoef
            target=y0.copy()
            eta=1. if args.transition=="instant" else 1-(1-beta)**j
            Znow=B+eta*(Z-B)
            Lnow=lift_base+eta*(lift-lift_base)
            delta=(Znow-B)@c0;delta[np.r_[P.outer,P.outer,P.outer]]=0
            delta[2*n:][P.inside]-=np.average(delta[2*n:][cage],weights=mass[cage])
            target[fi]+=delta[fi]+Lnow[fi]@dcoef
            gauge=np.average(target[2*n:][cage]-(Znow@c)[2*n:][cage],weights=mass[cage])
            offset=np.r_[target,c];offset[free]=0
            df=np.zeros((ne,81,2))
            if args.dynamic!="frozen":
                df+=np.array([(2*du[0][ids]-.5*du[1][ids])/dtstar for ids in elids])
            ab=hist[hist[:,0]==ref,3:6][0]
            if args.dynamic in ("ab","pressure","pressure_div"):
                df-=sum(ab[k]*dc[k] for k in range(3))
            f=base_force(act)+df
            fpack=pack(f)
            gl=gauge_load(c,gauge)
            rhs=AF@fpack+At@gl-AH@offset
            xx=cho_solve(factor,scale*rhs)
            # Native pressure RHS volume increment from same load and
            # extrapolated velocity history. Not an independent pressure overwrite.
            d_ex=(np.zeros(2*n) if args.dynamic=="frozen" else sum(ab[k]*e.flat(du[k]) for k in range(3)))
            dload=gather(df)
            rhs_delta=GT@(dload/np.tile(mglobal,2)-kappa*(curl@d_ex))
            constraint=None;lam=None
            if args.dynamic in ("pressure","pressure_div"):
                bp=act["native_rhs"][safe]+rhs_delta[safe]
                b=(np.r_[bp,np.zeros(len(safe))] if args.dynamic=="pressure_div" else bp)-E@offset
                lam=cho_solve(qc,Es@xx-b);xx-=V@lam
                constraint=e.norm(Es@xx-b)/max(e.norm(b),1e-30)
                e.req(constraint<1e-7,"pressure companion solve")
            y=offset.copy();y[free]=scale*xx
            res=H@(scale*xx)-rhs
            if lam is not None:res+=Ef.T@lam
            station=e.norm(scale*res)/max(e.norm(scale*rhs),1e-30)
            e.req(station<1e-7 and np.isfinite(y).all(),"stationarity")
            field=e.unflat(y[:3*n],n);dvel=field[:,:2]-act["base"][:,:2]
            newdc=conv(field[:,:2])-conv(act["base"][:,:2])
            rawdiff=X@y[:3*n]-X@y0
            # Baseline-anchored original relaxation; preserve measured
            # reference coefficient sequence, do not force fixed point.
            dnext=(1-beta)*dcoef+beta*rawdiff
            native_rhs=act["native_rhs"]+rhs_delta
            current=alpha*np.tile(mass,2)*y[:2*n]
            f_native=act["native_force"]+dload
            Hsp=np.r_[kappa*N["K"]@y[:n],kappa*(N["K"]+N["R"])@y[n:2*n]]
            gp=np.r_[N["Gz"]@y[2*n:3*n],N["Gr"]@y[2*n:3*n]]
            nr=current+Hsp+gp-f_native
            item={"step":st,"reference_step":ref,"map_fraction":eta,"recorded_reference":st<=end,
                "stationarity_relative":station,"pressure_companion_relative":constraint,
                "local_native_pressure_volume_residual_relative":e.rel((N["K"]@y[2*n:3*n])[safe],native_rhs[safe]),
                "physical_weak_continuity_safe_norm":e.norm(L["Dphys"][safe]@y[:2*n]),
                "native_net_momentum_relative":e.norm(nr[iv])/max(e.norm((f_native-current)[iv]),1e-30),
                "delta_velocity_max":e.mx(dvel), "delta_velocity_exterior_nodes_max":e.mx(dvel[~P.inside]), "delta_velocity_solid_nodes_max":e.mx(dvel[P.inside]),"delta_coefficient_relative":e.norm(dcoef)/max(e.norm(c0),1e-30),
                "coefficient_lag_relative":e.rel(X@y[:3*n],c),"history_load_delta_norm":e.norm(dload)}
            if j==0 or st==20000 or st==end or j==args.steps-1 or (j+1)%10==0:
                bf=None
                if st==20000:
                    with np.load(args.b/"bf_reference_t0p4.npz") as bf0:bf=tuple(bf0[k] for k in ("mu","w","wall"))
                item["metrics"]=e.full_metrics(P,N,Dn,GT,ip,field,c,q,w,bf)
                item["baseline_metrics"]=e.full_metrics(P,N,Dn,GT,ip,act["base"],c0,q,w,bf)
                if bf is not None:
                    with np.load(args.b/"bf_reference_t0p4.npz") as bf0:
                        grid=bf0["grid"];valid=bf0["valid"];refu=bf0["data"]
                        for label,region in (("near_wall",grid[:,3]==1),("extraction",grid[:,3]==2)):
                            idx=valid&region&(abs(grid[:,0])<=2)&(grid[:,1]<=2)
                            ww=grid[idx,2,None];refv=refu[idx,:2]
                            uu=P.sample(field,grid[idx,0],grid[idx,1])[0][:,:2]
                            item["BF_"+label+"_relative"]=float(np.sqrt(np.sum(ww*(uu-refv)**2)/np.sum(ww*refv**2)))
                np.savez_compressed(args.out/f"field_{begin}_{j+1:04d}.npz",xy=P.xy,field=field,base=act["base"],coeff=c,reference_coeff=c0)
            results.append(item)
            du=[dvel]+du[:2];dc=[newdc]+dc[:2];dcoef=dnext
            if e.mx(dvel[~P.inside])>.1 or e.mx(dvel[P.inside])>10. or e.norm(dcoef)>e.norm(c0):
                item["stop"]="perturbation safety threshold";break
        report["windows"][str(begin)]={"recorded_end":end,"completed_steps":len(results),"steps":results}
        e.dump(args.out/"report.json",report)
        print(args.dynamic,begin,len(results),results[-1]["delta_velocity_max"],flush=True)
    report["production_promotion"]=False
    e.dump(args.out/"report.json",report)
