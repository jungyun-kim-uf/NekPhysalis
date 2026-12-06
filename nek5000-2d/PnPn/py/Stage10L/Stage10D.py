#!/usr/bin/env python3
"""Stage10D-1: 32-rank native OPDIV/CDTP audit and unit-mode extension comparison.
No time integration; no solution overwrite; no new production constraint.
Regular extension is a control, not an optimized or accepted candidate.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import argparse,json,shutil,subprocess,tarfile
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor, cho_solve
import Stage9Y as sy
import Stage10A as ta
import Stage10C as tc
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import sy_regular as yr
HERE=Path(__file__).resolve().parent
A=sp.A
CASE="P8_D_NATIVE"
def req(x,msg):
    if not x: raise RuntimeError(msg)
def norm(x): return float(np.linalg.norm(x))
def rel(a,b): return norm(a-b)/max(norm(b),1e-30)
def dump(path,obj): path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
def prepare(args):
    src,manifest,bf,com=v.verify_base(args.previous)
    req(not args.out.exists(),"output already exists")
    f=sp.Field(src/"set0.f00004");req(f.affine and f.n==9,"P8 affine required")
    z,y,E,G0=v.target_map(8)
    old=v.parse_map((src/"set.usr").read_text(),8).reshape(-1,2,10)
    req(np.max(abs(old-G0))<1e-10,"baseline map mismatch")
    s0=v.read_s0(src)
    classical=np.zeros(10);classical[1]=A/(sp.NU*np.sqrt(3/(4*np.pi)))
    coeff=np.vstack([100*np.eye(10),classical,com[-1]])
    dest=args.out/CASE;dest.mkdir(parents=True)
    for h,n in manifest:
        target=dest/n;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/n,target)
    usr=dest/"set.usr";usr.write_text(usr.read_text()+"\n"+(HERE/"td_probe.f").read_text())
    core=dest/"ACTIVE_CORE_BK/core/plan4.f";t=core.read_text()
    anchor="         call bcdirvc  (vx,vy,vz,v1mask,v2mask,v3mask) "
    req(t.count(anchor)==1,"PLAN4 hook anchor")
    core.write_text(t.replace(anchor,anchor+"\n         call td_probe"))
    par=dest/"set.par";st=par.read_text()
    req(st.count("numSteps = 40000")==1,"numSteps")
    par.write_text(st.replace("numSteps = 40000","numSteps = 1"))
    sl=dest/"set.slurm";s=sl.read_text().replace("SN9R_COMBINED","SN10D_NATIVE")
    s=s.replace("*40000[","*1[")
    s=s[:s.index("grep -qi 'run successful: dying'")]+"""
test -s TD_COMPLETE || fail "native probe incomplete"
grep -Eq 'Number of MPI ranks[[:space:]]*:[[:space:]]*32([[:space:]]|$)' qh_runtime.log || fail "rank mismatch"
grep -q 'STAGE10D PROBE COMPLETE' qh_runtime.log || fail "missing completion log"
test "$(find . -maxdepth 1 -name 'td_rows_rank*.dat' | wc -l)" = 32 || fail "missing rank outputs"
"""
    req(not any(x in s for x in ("#SBATCH --account","#SBATCH --qos","#SBATCH --partition")),"default allocation required")
    sl.write_text(s)
    patches=np.flatnonzero(np.linalg.norm(f.center/A,axis=1)<7.0)
    rows=[]
    mature=[sp.Field(src/"set0.f00002"),f]
    _,_,history,_,_=sp.coefficient_history(src)
    for mode in range(1,29):
        c=coeff[(mode-1)%12];regular=12<mode<=24
        for k in patches:
            cx,cy=f.center[k]/A
            zz,rr=np.meshgrid(cx+z[:9]+.5,cy-.5+y if abs(cy-.5)<1e-8 else cy+f.x/2,indexing="ij")
            zz=zz.ravel();rr=rr.ravel();ss=np.hypot(zz,rr)
            ext=ss>=1-1e-12;vals=np.zeros((81,6))
            vals[ext,:3]=sp.lamb(zz[ext],rr[ext],c,True)
            inside=~ext
            if inside.any():
                req(f.ids[k] in (72,73),"unexpected solid element")
                base=0 if f.ids[k]==72 else 8
                ids=(np.arange(base,base+9)[:,None]*9+np.arange(9)[None,:]).ravel()
                vals[inside]=sy.make_inside(zz[inside],rr[inside],(old[ids]@c)[inside],c,s0,3 if regular else 0)
            if mode in (25,26):
                ff=mature[mode-25];kk=ff.lookup[int(f.ids[k])]
                vals[:,:3]=ff._affine_eval(np.full(81,kk),A*zz,A*rr)[:,:3]
            elif mode in (27,28):
                vals[:]=0
                vals[:,mode-27]=zz if mode==27 else rr
            q=np.clip(ss-5,0,1);vals*= (1-q*q*(3-2*q))[:,None]
            ii,jj=np.meshgrid(np.arange(1,10),np.arange(1,10),indexing="ij")
            rows.append(np.c_[np.full(81,mode),np.full(81,f.ids[k]),ii.ravel(),jj.ravel(),A*zz,A*rr,vals])
    arr=np.vstack(rows);req(np.isfinite(arr).all(),"nonfinite input")
    with (dest/"td_manufactured.dat").open("w") as h:
        h.write(f"28 {len(arr)}\n");np.savetxt(h,arr,fmt=["%d"]*4+["%.17e"]*8)
    labels=[f"{kind}_{name}" for kind in ("BASE","REG") for name in [f"basis_{i+1}" for i in range(10)]+["classical","HN5"]]+["actual_t0p4","actual_t0p8","axial_linear","radial_linear"]
    dump(args.out/"TD_preflight.json",dict(labels=labels,coeff=coeff.tolist(),actual_coeff=[history[20000].tolist(),history[40000].tolist()],patch_elements=len(patches),records=len(arr),scope=__doc__))
    (dest/"QH_READY").write_text("Stage10D native probe\n")
    names=[n for h,n in manifest]+["td_manufactured.dat"]
    (dest/"QH_INPUT_SHA256.txt").write_text("".join(f"{sp.sha(dest/n)}  {n}\n" for n in sorted(names)))
    dump(args.out/"QH_PAIR.json",dict(case=CASE,scope="diagnostic stop before pressure solve"))
    (args.out/"QH_PAIR_READY").write_text(sp.sha(args.out/"QH_PAIR.json")+"\n")
    subprocess.run(["bash","-n",str(sl)],check=True)
    sp.verify(dest);print("Stage10D prepared",len(arr),"records; 32 default MPI ranks")
def feedback_response(P,N,fields,mask,cage,mass,q,w,coeff):
    """One frozen local inverse response; no update of BDF/AB/nonlinear RHS.
    Fixed outer patch values, fixed pressure-cage mean; no global stability claim.
    """
    fixed=np.c_[~mask[:,0]|P.outer,~mask[:,1]|P.outer|P.axis,~mask[:,2]|P.outer]
    p,v,H,G,Hf,Gf,fac,R=tc.matrices(P,N,fixed)
    req(cage.any() and np.all(fixed[cage,2]) and not np.any(P.outer[cage]),"pressure cage not interior fixed")
    K=N["K"];kp=cho_factor(K[np.ix_(p,p)])
    pres=fixed[:,2]&~P.outer
    vel=np.r_[fixed[:,0]&~P.outer,fixed[:,1]&~P.outer&~P.axis]
    sh=1.14*np.c_[q,np.sqrt(1-q*q)]
    def respond(target):
        # target shape n x 3 x n_modes. Pressure anchor mean held fixed.
        nt=target.shape[2]
        dp=np.zeros((P.n,nt));du=np.zeros((2*P.n,nt))
        shift=np.average(target[cage,2],weights=mass[cage],axis=0)
        dp[pres]=target[pres,2]-shift
        dp[p]=cho_solve(kp,-K[p]@dp)
        zz=np.concatenate([target[:,0],target[:,1]],axis=0)
        du[vel]=zz[vel]
        rhs=-H[v]@du-G[v]@dp
        du[v]=cho_solve(fac,rhs)
        sol=np.stack([du[:P.n],du[P.n:],dp],axis=1)
        b=np.linalg.norm(rhs);pp=np.linalg.norm(K[p]@dp)
        pressure_rhs=-K[np.ix_(p,np.flatnonzero(pres))]@dp[pres]
        mr=np.linalg.norm(H[v]@du+G[v]@dp)/max(b,1e-30)
        pr=pp/max(np.linalg.norm(pressure_rhs),1e-30)
        res=[]
        for j in range(nt):
            f=P.sample(sol[:,:,j],*sh.T)[0]
            res.append(sp.raw_from_rule(q,w,*f.T))
        return np.array(res).T,sol,dict(momentum_relative_closure=float(mr),pressure_relative_closure=float(pr),
                  pressure_cage_mean_max=float(np.max(abs(np.average(dp[cage],weights=mass[cage],axis=0)))))
    ret={"scope":"fixed source and artificial outer values; native local inverse PPE plus BDF2 Helmholtz; no AB/BDF history evolution or nonlinear feedback; not global stability analysis",
         "pressure_cage_unique":int(cage.sum()),"pressure_free":len(p),"velocity_free":len(v),"maps":{}}
    for k,tag in [(0,"BASE"),(12,"REG")]:
        target=np.moveaxis(np.asarray(fields[k:k+10]),0,2)/100.
        J,sol,cl=respond(target)
        independent,_,_=respond(np.asarray(fields[k+11])[:,:,None])
        Jb=.99*np.eye(10)+.01*J
        ret["maps"][tag]=dict(**cl,loop_matrix=J.tolist(),spectral_radius=float(max(abs(np.linalg.eigvals(J)))),
            relaxed_beta_0p01_spectral_radius=float(max(abs(np.linalg.eigvals(Jb)))),
            relaxed_beta_0p01_norm2=float(np.linalg.norm(Jb,2)),
            independent_HN5_relative=rel((J@coeff)[:,None],independent))
    return ret
def analyze(args):
    d=args.out/CASE;sp.verify(d)
    req((d/"TD_COMPLETE").read_text().strip()=="28 divergence probes complete","completion marker")
    files=sorted(d.glob("td_rows_rank*.dat"));req(len(files)==32,"rank files")
    arr=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size])
    req(arr.shape==(28*648,22) and np.isfinite(arr).all(),"raw shape")
    pre=json.loads((args.out/"TD_preflight.json").read_text())
    P=ta.Patch();N=P.assemble("native",9);C=P.assemble("fluid",64)
    D=tc.div_matrix(P,"native",9);Df=tc.div_matrix(P,"fluid",64)
    Dfull=tc.div_matrix(P,"full",64)
    F=P.assemble("full",64);Gfull=np.hstack([F["Gz"].T,F["Gr"].T])
    G=np.hstack([N["Gz"].T,N["Gr"].T]);Gf=np.hstack([C["Gz"].T,C["Gr"].T])
    # Physical Green identity: Df+Gf = outer flux + sphere flux.
    # On interior test rows outer flux vanishes. Sphere normal is -e_R.
    mu,r,w=P.wall(128)
    flux=np.zeros((P.n,2*P.n))
    for e in P.els:
        if not e["cut"]:continue
        ix=e["ids"];k=mu<0 if e["i"]==1 else mu>=0
        B,_,_=P.basis(e,mu[k],r[k])
        flux[np.ix_(ix,ix)]+=B.T@((-w[k]*mu[k])[:,None]*B)
        flux[np.ix_(ix,ix+P.n)]+=B.T@((-w[k]*r[k])[:,None]*B)
    inner=~P.outer
    # Native radial axis columns are fixed zero and not valid arbitrary radial test modes.
    valid=np.r_[np.ones(P.n,bool),~P.axis]
    green=rel((Df+Gf)[np.ix_(inner,valid)],flux[np.ix_(inner,valid)])
    result={"scope":__doc__,"physical_green_identity_relative":green,"probes":{}}
    fields=[];ops=[];mask_ref=None;cage_ref=None
    q,wq=np.loadtxt(d/"QH_RULE.dat").T
    for mode,label in enumerate(pre["labels"],1):
        a=arr[arr[:,0]==mode];req(len(np.unique(a[:,1:4],axis=0))==648,"duplicate/missing local rows")
        dist,ids=P.tree.query(a[:,4:6]/A);req(max(dist)<1e-10,"geometry")
        _,first=np.unique(ids,return_index=True);req(len(first)==P.n,"assembled nodes")
        first=first[np.argsort(ids[first])]
        v0=a[first,12:15];fields.append(v0)
        localD=np.zeros(P.n);localG=np.zeros(P.n)
        np.add.at(localD,ids,a[:,15]);np.add.at(localG,ids,a[:,17])
        actualD=a[first,16];actualG=a[first,18]
        req(np.max(abs(a[:,12:15]-v0[ids]))<1e-9,"shared fields")
        req(np.max(abs(a[:,16]-actualD[ids]))<1e-10 and np.max(abs(a[:,18]-actualG[ids]))<1e-10,"shared assembly")
        vel=v0[:,:2].T.ravel();free=inner&(a[first,11]>.5)
        req(free.any(),"no free pressure rows")
        # Dimensionless matrix times a^2 gives physical weak rows.
        predD=A*A*(D@vel);predG=A*A*(G@vel)
        mass=1/a[first,7]
        masks=a[first,9:12]>.5;cage=a[first,21]>.5
        req(np.array_equal(a[:,9:12]>.5,masks[ids]) and np.array_equal(a[:,21]>.5,cage[ids]),"shared masks")
        if mask_ref is None:mask_ref=masks.copy();cage_ref=cage.copy()
        req(np.array_equal(mask_ref,masks) and np.array_equal(cage_ref,cage),"probe-dependent masks")
        def rms(x,sel): return float(np.sqrt(np.sum(x[sel]**2/mass[sel])/np.sum(mass[sel])))
        result["probes"][label]=dict(
            opdiv_native_relative_inner=rel(predD[inner],actualD[inner]),
            cdtp_native_relative_inner=rel(predG[inner],actualG[inner]),
            opdiv_assembly_relative_inner=rel(localD[inner],actualD[inner]),
            cdtp_assembly_relative_inner=rel(localG[inner],actualG[inner]),
            opdiv_free_RMS_s_inv=rms(actualD,free),
            cdtp_free_RMS_s_inv=rms(actualG,free),
            physical_strong_RMS_s_inv=tc.strong_div_rms(P,v0,"fluid"),
            physical_cut_RMS_s_inv=tc.strong_cut_div_rms(P,v0),
            physical_projected_RMS_native_mass=rms(A*A*(Df@vel),free),
            full_exact_projected_RMS_native_mass=rms(A*A*(Dfull@vel),free),
            physical_wall_flux_identity_relative=rel(((Df+Gf)@vel)[inner],(flux@vel)[inner]))
        # Signed native+gradient balance: exact full quadrature has zero
        # outer contribution on inner rows; physical portion has sphere flux.
        quad=A*A*((D+G-Dfull-Gfull)@vel)
        solid=A*A*((Dfull+Gfull-Df-Gf)@vel)
        sphere=A*A*(flux@vel)
        bal=actualD+actualG
        result["probes"][label]["signed_green_balance"]={
            "actual_OPDIV_plus_CDTP_RMS":rms(bal,free),
            "native_minus_exact_full_quadrature_RMS":rms(quad,free),
            "solid_exact_RMS":rms(solid,free),
            "sphere_flux_RMS":rms(sphere,free),
            "closure_relative_inner":rel((quad+solid+sphere)[inner],bal[inner]),
            "closure_absolute_inner":float(np.max(abs((quad+solid+sphere-bal)[inner])))}
        c=np.array(pre["coeff"][(mode-1)%12] if mode<=24 else pre["actual_coeff"][mode-25] if mode<=26 else np.zeros(10))
        mu0,ww=sp.gauss_wall()
        vv=P.sample(v0,mu0,np.sqrt(1-mu0**2))[0]
        rot=sp.rotate(vv[:,:2],mu0)
        result["probes"][label].update(Un_RMS=float(sp.wrms(rot[:,0],ww)),Ut_RMS=float(sp.wrms(rot[:,1],ww)))
        shell=P.sample(v0,1.14*q,1.14*np.sqrt(1-q*q))[0]
        raw=sp.raw_from_rule(q,wq,*shell.T)
        if mode<=26: result["probes"][label]["extraction_relative"]=rel(raw,c)
        else:
            expected=(1 if mode==27 else 2)/A
            result["probes"][label]["opdiv_constant_relative_inner"]=rel(actualD[inner],expected*mass[inner])
        # Compare actual local radial-axis quadrature factor to native mass/r.
        # The axis uses a special radial derivative limit rather than division by zero.
        axis=inner&P.axis;nonaxis=inner&~P.axis
        result["probes"][label].update(
            opdiv_native_relative_axis=rel(predD[axis],actualD[axis]),
            opdiv_native_relative_nonaxis=rel(predD[nonaxis],actualD[nonaxis]))
        sel=a[:,5]>1e-12
        result["probes"][label]["baxm1_vs_mass_over_r_relative"]=rel(a[sel,20],a[sel,6]/a[sel,5])
        ops.append(np.c_[actualD,actualG])
    # A genuine linearity check against independent combined HN5 native probes.
    c=np.array(pre["coeff"][-1])/100
    result["linearity"]={}
    for k,kind in [(0,"BASE"),(12,"REG")]:
        pred=np.tensordot(c,np.array(ops[k:k+10]),axes=1)
        result["linearity"][kind]=dict(native_rows_relative=rel(pred[inner],ops[k+11][inner]),
             field_relative=rel(np.tensordot(c,np.array(fields[k:k+10]),axes=1),fields[k+11]))
    # Only interpret inverse-response with matrices verified against actual native rows.
    mx=max(max(x["opdiv_native_relative_inner"],x["cdtp_native_relative_inner"]) for x in result["probes"].values())
    controls=max(result["probes"][k]["opdiv_constant_relative_inner"] for k in ("axial_linear","radial_linear"))
    result["matrix_gate"]={"max_native_action_relative":mx,"linear_control_relative":controls,
        "action_tolerance":1e-8,"physical_green_tolerance":1e-8,
        "pass":bool(mx<1e-8 and controls<1e-8 and green<1e-8)}
    if result["matrix_gate"]["pass"]:
        result["frozen_coefficient_feedback"]=feedback_response(P,N,fields,mask_ref,cage_ref,mass,q,wq,np.array(pre["coeff"][-1]))
    else:
        result["frozen_coefficient_feedback"]={"status":"SKIPPED: native matrix verification failed; investigate mismatch before designing map"}
    dump(args.out/"TD_audit.json",result)
    np.savez_compressed(args.out/"TD_native_fields.npz",fields=np.array(fields),operators=np.array(ops),xy=P.xy,coeff=np.array(pre["coeff"]),mask=mask_ref,pressure_cage=cage_ref,mass=mass)
    print(json.dumps(result,indent=2))
def collect(args):
    req(not args.archive.exists(),"archive exists")
    d=args.out/CASE
    with tarfile.open(args.archive,"w:gz") as t:
        for f in args.out.glob("TD_*"):
            if f.is_file():t.add(f,arcname=str(f.relative_to(args.out.parent)))
        for f in d.iterdir():
            if f.is_file() and (f.name.startswith(("td_","TD_","qh_","slurm_","QH_")) or f.name in ("set.usr","set.par","SIZE","set.slurm")):
                t.add(f,arcname=str(f.relative_to(args.out.parent)))
        t.add(d/"ACTIVE_CORE_BK/core/plan4.f",arcname=str((d/"ACTIVE_CORE_BK/core/plan4.f").relative_to(args.out.parent)))
    print(args.archive)
if __name__=="__main__":
    ap=argparse.ArgumentParser();sub=ap.add_subparsers(dest="cmd",required=True)
    for cmd in ("prepare","check","analyze","collect"):
        p=sub.add_parser(cmd);p.add_argument("--out",type=Path,required=True)
        if cmd=="prepare":p.add_argument("--previous",type=Path,required=True)
        if cmd=="collect":p.add_argument("--archive",type=Path,required=True)
    a=ap.parse_args()
    if a.cmd=="check":sp.verify(a.out/CASE)
    else:globals()[a.cmd](a)
