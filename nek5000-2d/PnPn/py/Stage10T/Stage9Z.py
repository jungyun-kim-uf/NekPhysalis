#!/usr/bin/env python3
'''Stage9Z: pressure-only continuation; frozen solved PPE/BDF2 response and
matched 100-step coupled tests. Full runs are optional explicit follow-up.
No added forcing, exact trace, new masks, or change to production PLAN4.
'''
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[k]="1"
import argparse, json, shutil, subprocess, re, tarfile, traceback
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9Q_parallel_improvements as sq
import NekPhysalis_stage9R_combined_32 as sr
import NekPhysalis_stage9V_verify_32 as v
from Stage9W_rootcause_audit import wall_derivs, modes, shear_div_modes

HERE=Path(__file__).resolve().parent
NAMES=("P8_Z_BASE","P8_Z_CORE_C2","P8_Z_SURFACE_C2")
FROZEN="P8_Z_FROZEN"
DT=2e-5
PATCH=(71,72,73,74,232,233)
req=sp.req

def once(s,a,b):
    req(s.count(a)==1,f"expected exactly one source anchor: {a!r}")
    return s.replace(a,b,1)

def patch_usr(s,name,steps):
    if name!="P8_Z_BASE":
        s+="\n"+(HERE/"sz_pressure.f").read_text()
    if name=="P8_Z_CORE_C2":
        s=once(s,"call sn9n_core_pressure(xx,yy,zz,rr,aa,sm_min,pt)",
                 "call sz_c2_pressure(xx,yy,zz,rr,aa,sm_min,pt)")
    elif name=="P8_Z_SURFACE_C2":
        # Modify both the gauge-selection cage target and deep core target,
        # not the exterior Lamb evaluation routine used elsewhere.
        a,b,_=sp.get_sub(s,"sm_lift_begin")
        sub=s[a:b]
        sub=once(sub,"call s35ad_axisym8_press(xx,yy,zz,rr,aa,pt)",
                 "call sz_c2_pressure(xx,yy,zz,rr,aa,1.0d0,pt)")
        sub=once(sub,"call sn9n_core_pressure(xx,yy,zz,rr,aa,sm_min,pt)",
                 "call sz_c2_pressure(xx,yy,zz,rr,aa,1.0d0,pt)")
        s=s[:a]+sub+s[b:]
    elif name==FROZEN:
        s+="\n"+(HERE/"sz_frozen.f").read_text()
    if steps==100:
        s=once(s,"      if (sf_step.eq.25) sf_want=.true.",
                 "      if (sf_step.eq.25) sf_want=.true.\n"
                 "      if (sf_step.eq.50) sf_want=.true.\n"
                 "      if (sf_step.eq.75) sf_want=.true.")
    return s

def patch_slurm(s,name,steps,ranks):
    s=once(s,"#SBATCH --job-name=SN9R_COMBINED",f"#SBATCH --job-name={name}")
    if ranks==8:
        s=once(s,"#SBATCH --nodes=1","#SBATCH --account=ccmt\n#SBATCH --qos=ccmt\n#SBATCH --nodes=1")
        s=s.replace("--ntasks=32","--ntasks=8").replace("--ntasks-per-node=32","--ntasks-per-node=8")
        s=s.replace('"32"','"8"').replace("exactly 32 MPI","exactly 8 MPI")
        s=s.replace("*32[","*8[").replace("*32(","*8(").replace("-n 32 ","-n 8 ").replace("-np 32 ","-np 8 ")
        s=s.replace("ranks=32","ranks=8")
        s=once(s,"#SBATCH --time=1-12:00:00","#SBATCH --time=01:00:00")
    s=s.replace("*40000[",f"*{steps}[").replace('"40000"',f'"{steps}"')
    s=s.replace("'40000 32'",f"'{steps} {ranks}'").replace("incomplete full run","incomplete run")
    s=s.replace("SN9R P8_HARMONIC_HN5_DIV_TARGET cold-start",name+" cold-start")
    if name==FROZEN:
        s=s[:s.index("grep -qi 'run successful: dying'")]+'''
test -s SZ_COMPLETE || fail "frozen probe did not finish"
grep -q 'STAGE9Z FROZEN COMPLETE' qh_runtime.log || fail "missing completion log"
grep -Eq 'Number of MPI ranks[[:space:]]*:[[:space:]]*8([[:space:]]|$)' qh_runtime.log || fail "runtime rank mismatch"
test "$(find . -maxdepth 1 -name 'sz_frozen_rank*.dat' | wc -l)" = 8 || fail "missing rank files"
test "$(wc -l < sz_frozen_history.dat)" = 4 || fail "missing response history"
'''
    return s

def pressure_target(z,r,c,s0,regular=False):
    # Independent dimensionless radial evaluation, Pa.
    ss=np.hypot(z,r)
    pp=np.zeros_like(ss)
    nz=ss>1e-12
    q=ss[nz];mu=z[nz]/q
    for n,(P,F) in enumerate(np.asarray(c).reshape(-1,2),1):
        B=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        rad=np.empty_like(q)
        outside=q>=s0
        rad[outside]=q[outside]**(-n-1)
        x=q[~outside]/s0
        h=x*x-1
        f=1-(2*n+1)/2*h+(2*n+1)*(2*n+3)/8*h*h if regular else 1
        rad[~outside]=s0**(-n-1)*x**n*f
        pp[nz]+=(P*q**n+B*rad)*np.sqrt((2*n+1)/(4*np.pi))*sp.Legendre.basis(n)(mu)
    return pp*sp.NU**2/sp.A**2

def native_patch(f):
    # Exact native GLL/GLJ nodes; field file is GLL representation.
    z,y=sp.nodes(8)
    out=[]
    for eid in PATCH:
        i=f.lookup[eid]
        cx,cy=f.center[i]/sp.A
        zz,rr=np.meshgrid(cx+z[:9]+.5,
            cy-.5+y if abs(cy-.5)<1e-8 else cy+f.x/2,indexing="ij")
        xyz=sp.A*np.c_[zz.ravel(),rr.ravel()]
        u=f._affine_eval(np.full(81,i),xyz[:,0],xyz[:,1])[:,:3]
        ii,jj=np.meshgrid(np.arange(1,10),np.arange(1,10),indexing="ij")
        out.append(np.c_[np.full(81,eid),ii.ravel(),jj.ravel(),xyz,u])
    return np.vstack(out)

def prepare(args):
    src,manifest,bf,com=v.verify_base(args.previous)
    root=args.out
    req(not root.exists(),"output exists; never overwrite")
    req(not(args.full and (args.frozen_only or args.short_only)),"--full incompatible with short/frozen flags")
    req(not(args.frozen_only and args.short_only),"select one mode")
    if args.full:
        names=tuple(args.cases or NAMES[1:])
        req(set(names)<=set(NAMES[1:]),"full baseline already available; select candidates")
    elif args.frozen_only:names=(FROZEN,)
    elif args.short_only:names=tuple(args.cases or NAMES)
    else:names=(FROZEN,)+tuple(args.cases or NAMES)
    req(len(set(names))==len(names) and set(names)<=set(NAMES+(FROZEN,)),"invalid cases")
    root.mkdir(parents=True)
    configs={}
    s0=v.read_s0(src)
    sp.ACTIVE_HN=5
    _,raw,com,last,_=sp.coefficient_history(src)
    # Store actual mature state references for self-contained frozen analysis.
    refs=[]
    shutil.copy2(bf,root/"bf_reference_t0p4.npz");refs.append("bf_reference_t0p4.npz")
    q,w=np.loadtxt(src/"QH_RULE.dat").T
    mu,ww=sp.gauss_wall()
    for k in (20000,40000):
        f=sp.Field(src/f"set0.f{k//10000:05d}")
        req(f.step==k and abs(f.time-k*DT)<1e-8,"baseline field metadata")
        patch=native_patch(f)
        grid=sp.common_grid()
        path=root/f"reference_9R_t{k:06d}.npz"
        np.savez(path,patch=patch,coeff_applied=com[k-1],coeff_current=com[k],
                 raw_coeff=raw[k],coeff=com[k],q=q,qw=w,mu=mu,w=ww,time=f.time,
                 wall=f.wall(mu),grid=grid,data=f.affine_sample(grid[:,:2]))
        refs.append(path.name)
    for name in names:
        frozen=name==FROZEN
        steps=1 if frozen else (40000 if args.full else 100)
        ranks=32 if args.full else 8
        d=root/name;d.mkdir()
        paths=[rel for _,rel in manifest]
        for rel in paths:
            dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst)
        usr=d/"set.usr";usr.write_text(patch_usr(usr.read_text(),name,steps))
        # Exact original pressure/momentum solver for every time integration.
        if frozen:
            cf=d/"ACTIVE_CORE_BK/core/plan4.f"
            anchor="         call bcdirvc  (vx,vy,vz,v1mask,v2mask,v3mask) "
            cf.write_text(once(cf.read_text(),anchor,anchor+"\n         call sz_frozen"))
            with (d/"sz_coefficients.dat").open("w") as h:
                h.write("4\n")
                for k in (20000,40000):
                    for kind in (1,2):
                        h.write(f"{k} {kind} "+" ".join(f"{c:.17e}" for c in com[k-1])+"\n")
            paths.append("sz_coefficients.dat")
        else:
            req(sp.sha(d/"ACTIVE_CORE_BK/core/plan4.f")==sp.sha(src/"ACTIVE_CORE_BK/core/plan4.f"),"production PLAN4 changed")
        if ranks==8:
            size=d/"SIZE";size.write_text(once(size.read_text(),"lpmin=32","lpmin=8"))
        par=d/"set.par";txt=par.read_text()
        txt=once(txt,"numSteps = 40000",f"numSteps = {steps}")
        if not args.full:txt=once(txt,"writeInterval = 10000",f"writeInterval = {1 if frozen else 25}")
        par.write_text(txt)
        sl=d/"set.slurm";sl.write_text(patch_slurm(sl.read_text(),name,steps,ranks))
        conf=json.loads((d/"sf_config.json").read_text())
        conf.update(order=8,steps=steps,ranks=ranks,ccmt=(ranks==8),
                    write_interval=steps//4 if not frozen else 1,
                    final_time=0 if frozen else DT*steps,
                    walltime="01:00:00" if ranks==8 else "1-12:00:00",
                    stage9z_variant=name,
                    pressure_treatment={
                        FROZEN:"diagnostic pressure response",
                        NAMES[0]:"original HARMONIC",
                        NAMES[1]:"C2 below existing pressure-cage minimum",
                        NAMES[2]:"C2 matched at sphere surface for all interior constraints"}[name],
                    scope="frozen response" if frozen else "coupled cold start",
                    status="experimental_MPI_unvalidated")
        if steps==100:conf["milestones"]=[1,2,3,10,25,50,75,100]
        (d/"sf_config.json").write_text(json.dumps(conf,indent=2)+"\n")
        (d/"QH_READY").write_text("Stage9Z; immutable 9R source; "+name+"\n")
        sp.write_manifest(d,paths)
        configs[name]={"steps":steps,"ranks":ranks,"mode":"frozen" if frozen else "coupled",
                       "dt":DT,"pressure_treatment":conf["pressure_treatment"]}
        subprocess.run(["bash","-n",str(sl)],check=True)
        sp.verify(d)
    (root/"SZ_REFERENCE_SHA256.txt").write_text("".join(sp.sha(root/n)+"  "+n+"\n" for n in refs))
    sp.dump(root/"QH_PAIR.json",configs)
    (root/"QH_PAIR_READY").write_text(sp.sha(root/"QH_PAIR.json")+"\n")
    check(root)

def check(root):
    req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(bool(cfg) and set(cfg)<=set(NAMES+(FROZEN,)),"case list")
    for h,n in sp.readmanifest(root/"SZ_REFERENCE_SHA256.txt"):
        req(sp.sha(root/n)==h,"reference checksum changed")
    for name,c in cfg.items():
        d=root/name
        rows=sp.verify(d)
        req(len(rows)==(167 if name==FROZEN else 166),"input manifest count")
        sl=(d/"set.slurm").read_text()
        req(f"#SBATCH --ntasks={c['ranks']}\n" in sl and f"#SBATCH --ntasks-per-node={c['ranks']}\n" in sl,"Slurm ranks")
        req(f"Number of MPI ranks[[:space:]]*:[[:space:]]*{c['ranks']}(" in sl,"runtime rank guard")
        req("#SBATCH --partition" not in sl,"partition must not be set")
        if c["ranks"]==8:
            req("#SBATCH --account=ccmt\n" in sl and "#SBATCH --qos=ccmt\n" in sl,"ccmt policy")
        else:
            req("#SBATCH --account" not in sl and "#SBATCH --qos" not in sl,"default policy")
        req(c["ranks"]==(32 if c["steps"]==40000 else 8),"resource mismatch")
        req(c["steps"] in (1,100,40000),"step policy")
        if name!=FROZEN:
            req(sp.sha(d/"ACTIVE_CORE_BK/core/plan4.f")=="49e3ac0f115571f95c3ba9fcb3eb2fcf2924747ce28ddf5c672d96e56918efd6","production PLAN4 hash")
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        print(name,"CHECKSUM PASS")
    return cfg

def patch_sample(tab,coords):
    # tab columns: eid,i,j,z,r,uz,ur,p. Output values + u derivatives + p derivatives.
    out=np.empty((len(coords),9))
    centers=np.array([tab[tab[:,0]==eid,3:5].mean(0) for eid in PATCH])
    # GLJ node arithmetic mean is not the element center; use bounding box.
    centers=np.array([(tab[tab[:,0]==eid,3:5].min(0)+tab[tab[:,0]==eid,3:5].max(0))/2 for eid in PATCH])
    loc=np.argmin(np.linalg.norm(coords[:,None,:]-centers[None,:,:],axis=2),axis=1)
    for ix,eid in enumerate(PATCH):
        mask=loc==ix
        if not mask.any():continue
        tt=tab[tab[:,0]==eid]
        tt=tt[np.lexsort((tt[:,2],tt[:,1]))]
        zz=tt[:,3].reshape(9,9)[:,0];rr=tt[:,4].reshape(9,9)[0,:]
        q=coords[mask]
        req(np.all(q>=np.array([zz[0],rr[0]])-1e-9) and np.all(q<=np.array([zz[-1],rr[-1]])+1e-9),"point outside patch")
        X=sp.BarycentricInterpolator(zz,np.eye(9),axis=0)
        Y=sp.BarycentricInterpolator(rr,np.eye(9),axis=0)
        x,y=X(q[:,0]),Y(q[:,1]);dx,dy=X.derivative(q[:,0]),Y.derivative(q[:,1])
        val=tt[:,5:8].reshape(9,9,3)
        M=lambda a,b:np.einsum("qi,qj,ijc->qc",a,b,val)
        u,uz,ur=M(x,y),M(dx,y),M(x,dy)
        out[mask]=np.c_[u,uz[:,0],ur[:,0],uz[:,1],ur[:,1],uz[:,2],ur[:,2]]
    return out

def wall_stats(wall,mu,w,c):
    # First seven columns match Field.wall. Last two are p gradients.
    vv,_=sp.wall_values(wall[:,:7],mu,w)
    L,_=sp.lamb_wall(mu,c,w)
    ans=sp.wall_metrics(vv,L,mu,w)
    if wall.shape[1]>=9:
        pn=wall[:,7]*mu+wall[:,8]*np.sqrt(1-mu*mu)
        a=modes(pn,mu,w);b=shear_div_modes(vv[:,3],mu,w)
        ans.update(mean_normal_pressure_gradient=float(a[0]),pn_modes=a.tolist(),
                   wall_compatibility_0_12=float(np.linalg.norm(a+b)),
                   normal_gradient_RMS=float(sp.wrms(pn,w)))
    return ans

def frozen_analysis(root,d,report):
    req((d/"SZ_COMPLETE").read_text().strip()=="4 frozen responses complete","incomplete frozen job")
    fs=sorted(d.glob("sz_frozen_rank*.dat"))
    req(len(fs)==8,"missing rank files")
    rows=np.vstack([np.loadtxt(f,ndmin=2) for f in fs if f.stat().st_size])
    hist=np.loadtxt(d/"sz_frozen_history.dat",ndmin=2)
    req(rows.shape==(1944,16) and np.isfinite(rows).all(),"unexpected frozen row data")
    req(hist.shape==(4,18) and np.isfinite(hist).all(),"unexpected frozen history")
    req(np.array_equal(hist[:,:3],np.array([[1,20000,1],[2,20000,2],[3,40000,1],[4,40000,2]])),"history order")
    req(np.all(hist[:,8]<=np.maximum(1e-9,1e-7*hist[:,7])) and
        np.max(hist[:,9:11])<=1e-10 and np.max(hist[:,15])<=1e-10 and
        np.all(hist[:,12]<=np.maximum(1e-7,1e-7*hist[:,11])) and
        np.all(hist[:,14]<=np.maximum(1e-7,1e-7*hist[:,13])),"runtime response residual/mask violation")
    out={"scope":"same pressure RHS and BDF2 momentum source, same old coefficients and masks; not a new coupled trajectory","responses":{}}
    bf=root/"bf_reference_t0p4.npz"
    for i,(k,kind) in enumerate([(20000,1),(20000,2),(40000,1),(40000,2)],1):
        a=rows[rows[:,0]==i]
        a=a[np.lexsort((a[:,3],a[:,2],a[:,1]))]
        req(a.shape==(486,16) and len(np.unique(a[:,1:4],axis=0))==486,"frozen patch rows")
        with np.load(root/f"reference_9R_t{k:06d}.npz") as b:
            base=b["patch"];base=base[np.lexsort((base[:,2],base[:,1],base[:,0]))]
            req(np.array_equal(base[:,:3],a[:,1:4]) and np.max(abs(base[:,3:5]-a[:,4:6]))<1e-10,"frozen coordinates")
            mu,w,q,qw,c,raw=[b[x] for x in ("mu","w","q","qw","coeff_applied","raw_coeff")]
            mark=a[:,6]>.5;sel=a[:,7]>.5
            req(int(mark.sum())==104 and int(sel.sum())==22,"pressure cage count")
            s0=hist[i-1,4]
            z,r=base[:,3:5].T/sp.A
            old=pressure_target(z,r,c,s0)
            new=pressure_target(z,r,c,s0 if kind==1 else 1.,True)
            # Core C2 preserves cage exactly.
            req(np.max(abs(old[mark]-a[mark,9]))<1e-9 and np.max(abs(new[mark]-a[mark,10]))<1e-9,"runtime target formula")
            gauge=base[mark,7]-a[mark,9]
            req(np.max(abs(gauge-np.mean(gauge)))<1e-7,"archived applied coefficient/target mismatch")
            req(np.max(abs(a[mark,12]-a[mark,11]))<1e-10,"frozen pressure constraint")
            # Compare field addition to original actual 9R field.
            trial=base.copy();trial[:,5:8]+=a[:,[13,14,12]]
            coords=sp.A*np.c_[mu,np.sqrt(1-mu*mu)]
            w0=patch_sample(base,coords);w1=patch_sample(trial,coords)
            req(np.max(abs(w0[:,:7]-b["wall"]))<1e-7,"native wall reference reconstruction")
            base_stats=wall_stats(w0,mu,w,c);trial_stats=wall_stats(w1,mu,w,c)
            theta=np.linspace(0,np.pi,14401);dm=np.cos(theta)
            dc=sp.A*np.c_[dm,np.sin(theta)]
            for table,stats in ((base,base_stats),(trial,trial_stats)):
                uv=sp.rotate(patch_sample(table,dc)[:,:2],dm)
                stats.update(Un_sample_max=float(np.max(abs(uv[:,0]))),
                             Ut_sample_max=float(np.max(abs(uv[:,1]))),
                             Un_peak_theta_deg=float(np.degrees(theta[np.argmax(abs(uv[:,0]))])),
                             Ut_peak_theta_deg=float(np.degrees(theta[np.argmax(abs(uv[:,1]))])))
            # Spherical-harmonic extraction using original QE16 shell.
            shell=1.14*sp.A*np.c_[q,np.sqrt(1-q*q)]
            u0=patch_sample(base,shell);u1=patch_sample(trial,shell)
            c0=sp.raw_from_rule(q,qw,*u0[:,:3].T);c1=sp.raw_from_rule(q,qw,*u1[:,:3].T)
            label=f"t{k:06d}_{'CORE_C2' if kind==1 else 'SURFACE_C2'}"
            row={"step":k,"kind":kind, "history":dict(zip(
                     ("mode","reference_step","kind","outer_fixed_local_copies","s0","particle_fixed_local_copies",
                      "cage_gauge_shift","pressure_rhs_norm","pressure_free_residual",
                      "pressure_fixed_error","pressure_shared_error","axial_rhs_norm","axial_response_residual",
                      "radial_rhs_norm","radial_response_residual","velocity_fixed_error",
                      "max_delta_p","max_delta_u_component"),hist[i-1].tolist())),
                 "archived_target_max_gaugefree_error":float(np.max(abs(gauge-np.mean(gauge)))),
                 "base":base_stats,"trial":trial_stats,
                 "baseline_extraction_replay":float(np.linalg.norm(c0-raw)/max(1.,np.linalg.norm(raw))),
                 "extraction_change_relative":float(np.linalg.norm(c1-c0)/max(1.,np.linalg.norm(c0))),
                 "raw_trial_coeff":c1.tolist()}
            req(row["baseline_extraction_replay"]<1e-8,"baseline extraction replay")
            if k==20000:
                with np.load(bf) as rbf:
                    req(np.allclose(mu,rbf["mu"],rtol=1e-10,atol=2e-13) and np.allclose(w,rbf["w"],rtol=1e-10,atol=2e-13),"BF surface grid")
                    bfvv,_=sp.wall_values(rbf["wall"],mu,w)
                    for key,wwall in [("base_BF",w0),("trial_BF",w1)]:
                        vv,_=sp.wall_values(wwall[:,:7],mu,w)
                        err=vv-bfvv
                        row[key]={"pressure_relative_RMS":sp.wrms(err[:,2],w)/sp.wrms(bfvv[:,2],w),
                                  "shear_relative_RMS":sp.wrms(err[:,3],w)/sp.wrms(bfvv[:,3],w),
                                  "traction_relative_RMS":sp.wrms(np.hypot(err[:,3],err[:,4]),w)/sp.wrms(np.hypot(bfvv[:,3],bfvv[:,4]),w)}
            np.savez(report/(label+".npz"),mu=mu,w=w,base=w0,trial=w1,patch_base=base,patch_trial=trial)
            out["responses"][label]=row
    return out

def analyze(args):
    root=args.out;cfg=check(root);sp.ACTIVE_HN=5
    report=root/"stage9z_analysis"
    req(not report.exists(),"analysis exists; choose a fresh root or preserve old analysis")
    report.mkdir()
    result={"scope":"frozen response separate from coupled run; compare equal physical times only",
            "cases":{}}
    # Existing mature-state baseline is for full-run comparisons only.
    if any(c["steps"]==40000 for c in cfg.values()):
        result["9R_BF_t0p4"]=sr.compare(root/"reference_9R_t020000.npz",root/"bf_reference_t0p4.npz",report,"9R")
        result["9R_wall"]={}
        for k in (20000,40000):
            with np.load(root/f"reference_9R_t{k:06d}.npz") as b:
                xyz=sp.A*np.c_[b["mu"],np.sqrt(1-b["mu"]**2)]
                result["9R_wall"][str(k)]=wall_stats(patch_sample(b["patch"],xyz),b["mu"],b["w"],b["coeff_current"])
    for name,c in cfg.items():
        d=root/name
        try:
            if name==FROZEN:
                result["frozen"]=frozen_analysis(root,d,report)
                continue
            steps=c["steps"];ranks=c["ranks"]
            rr=sp.case_audit(d,8,DT,steps,report/name,expected_beta=.01,ranks=ranks)
            _,raw,com,last,_=sp.coefficient_history(d)
            mu,w=sp.gauss_wall()
            for k,p in sp.read_checkpoints(d,8,DT).items():
                ff=sp.Field(p);uv,pg,lap,adv=wall_derivs(ff,mu)
                pn=pg[:,0]*mu+pg[:,1]*np.sqrt(1-mu*mu)
                tau=sp.wall_values(uv,mu,w)[0][:,3]
                aa=modes(pn,mu,w);bb=shear_div_modes(tau,mu,w)
                rr["checkpoints"][str(k)].update(
                    mean_normal_pressure_gradient=float(aa[0]),
                    wall_compatibility_0_12=float(np.linalg.norm(aa+bb)),
                    pn_modes=aa.tolist())
                if k==20000 and steps==40000:
                    npz=report/name/f"native_t{k:06d}.npz"
                    rr["BF_t0p4"]=sr.compare(npz,root/"bf_reference_t0p4.npz",report,name)
            result["cases"][name]=rr
        except Exception as e:
            result["cases"][name]={"error":str(e),"traceback":traceback.format_exc()}
            print(name,"AUDIT ERROR",str(e))
    if NAMES[0] in result["cases"] and "checkpoints" in result["cases"][NAMES[0]]:
        result["matched_short_control_ratios"]={}
        base=result["cases"][NAMES[0]]["checkpoints"]
        for name,c in result["cases"].items():
            if name==NAMES[0] or "checkpoints" not in c:continue
            ratios={}
            for k,row in c["checkpoints"].items():
                if k not in base or abs(row["time"]-base[k]["time"])>1e-10:continue
                ratios[k]={}
                for metric in ("Un_rms","Ut_rms","vector_rms","div_rms","Un_sample_max","Ut_sample_max",
                               "pressure_mismatch_rms","wall_compatibility_0_12","mean_normal_pressure_gradient"):
                    if metric in base[k] and abs(base[k][metric])>1e-30:
                        ratios[k][metric+"_ratio_to_BASE"]=abs(row[metric]/base[k][metric])
            result["matched_short_control_ratios"][name]=ratios
    sp.dump(report/"stage9z_audit.json",result)
    print(report/"stage9z_audit.json")

def collect(args):
    root=args.out.resolve()
    req(root.is_dir() and not args.archive.exists(),"missing root or archive exists")
    with tarfile.open(args.archive,"w:gz",compresslevel=4) as tar:
        for p in sorted(root.rglob("*")):
            rel=p.relative_to(root)
            if any(q in (".nek_qh","obj","__pycache__") for q in rel.parts):continue
            if not p.is_file() or p.is_symlink() or p.name=="nek5000":continue
            tar.add(p,arcname=str(Path(root.name)/rel),recursive=False)
        for p in HERE.iterdir():
            if p.is_file():tar.add(p,arcname="Stage9Z/"+p.name,recursive=False)
    print(args.archive)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="cmd",required=True)
    q=sub.add_parser("prepare")
    q.add_argument("--previous",type=Path,required=True)
    q.add_argument("--out",type=Path,required=True)
    q.add_argument("--full",action="store_true")
    q.add_argument("--frozen-only",action="store_true")
    q.add_argument("--short-only",action="store_true")
    q.add_argument("--cases",nargs="+",choices=NAMES)
    q=sub.add_parser("check");q.add_argument("--out",type=Path,required=True)
    q=sub.add_parser("analyze");q.add_argument("--out",type=Path,required=True)
    q=sub.add_parser("collect");q.add_argument("--out",type=Path,required=True);q.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.cmd=="prepare":prepare(a)
    elif a.cmd=="check":check(a.out)
    elif a.cmd=="analyze":analyze(a)
    else:collect(a)
if __name__=="__main__":main()
