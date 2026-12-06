#!/usr/bin/env python3
"""Stage9V: temporal/spatial verification of the immutable 9R PNPN baseline.

Four separate cold-start runs, 32 MPI ranks each. No new solver operator,
source masking, exact trace, direct forcing, or post-solve correction.
P8 dt=1e-5 and 5e-6; P10 and P12 dt=5e-6. Physical coupling relaxation
time held fixed. New P10/P12 HN5 DIV_TARGET maps use the same objective
as 9R, with native GLL/GLJ nodes. Existing 9R inputs are immutable.
Dependencies are included in the package: NumPy, SciPy and three modules.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(key,"1")
import argparse, json, re, shutil, subprocess, traceback, tarfile
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9Q_parallel_improvements as sq
import NekPhysalis_stage9R_combined_32 as sr

NAME=sr.NAME
MANIFEST="e71a9b6017ee63c7661e4d9bc1aff822b48af03c757aebe168f6adcddc10a86d"
BINARY={20000:"a97a07c3d1d4edfec206658e455f558d9b3c77244b044b4b200353b21c50d387",
        40000:"7ee46adeaa3055c0e9fa103416cd04604f0794b1cd3976039b817ffadc99bd2a"}
DT0=2e-5
BETA0=.01
HN=5
RANKS=32
CASES={"P8_R_DT10":(8,1e-5),"P8_R_DT05":(8,5e-6),
       "P10_R_DT05":(10,5e-6),"P12_R_DT05":(12,5e-6)}
req=sp.req

def config(name):
    p,dt=CASES[name]
    steps=round(.8/dt)
    beta=float(-np.expm1(dt/DT0*np.log1p(-BETA0)))
    # Startup step-index checks preserved; late checks at fixed physical times.
    milestones=sorted(set([1,2,3,10,25,100]+
                 [round(i*DT0/dt) for i in (1000,2500,5000,10000,20000,30000,40000)]))
    return dict(order=p,pressure_order=p,dt=dt,steps=steps,active_hn=HN,
                ranks=RANKS,ccmt=False,beta=beta,write_interval=steps//4,
                milestones=milestones,extraction_radius=1.14,
                stage9v_variant=name,source_case="exact archived 9R",
                pressure_rhs="unchanged 9R PLAN4",corrector="none",
                relaxation_time_s=float(-dt/np.log1p(-beta)),
                status="experimental_MPI_unvalidated")

def target_map(p):
    # Same HN5 DIV_TARGET least-squares objective as Stage9R.
    # All weights and supports remain unchanged; only the nodal basis changes.
    z,y=sp.nodes(p)
    Z,R=np.meshgrid(z,y,indexing="ij")
    zz,rr=Z.ravel(),R.ravel()
    ss=np.hypot(zz,rr)
    nc=2*HN
    E=np.zeros((len(ss),2,nc)); G=E.copy()
    ext=ss>1+1e-12
    for k,c in enumerate(np.eye(nc)):
        E[ext,:,k]=sp.lamb(zz[ext],rr[ext],c)
    support=(ss>=sp.CUT)&(ss<1-1e-12)
    ids=[np.flatnonzero(support&((rr>1e-12)|(k==0))) for k in range(2)]
    q,w=sp.grid(256); W=np.sqrt(w/2)
    M=sp.trace_matrix(z,y,q); D=sp.radial_trace_matrix(z,y,q)
    exact=np.stack([sp.lamb_radial(q,v) for v in np.eye(nc)],axis=-1)
    reg,eta=sp.LAM
    blocks=[];rhs=[]
    for k,i in enumerate(ids):
        blocks.append(np.vstack([M[:,i]*W[:,None],
                   eta*D[:,i]*W[:,None],reg*np.eye(len(i))]))
        rhs.append(np.vstack([-(M@E[:,k,:])*W[:,None],
                   eta*(exact[:,k,:]-D@E[:,k,:])*W[:,None],
                   np.zeros((len(i),nc))]))
    B=block_diag(*blocks); b=np.vstack(rhs)
    qz,qr,qw=sq.exterior_rule()
    M0,Dz,Dr=sq.matrices(z,y,qz,qr)
    Rop=Dr+M0/qr[:,None]
    B=np.vstack([B,eta*np.sqrt(qw)[:,None]*
                 np.hstack([Dz[:,ids[0]],Rop[:,ids[1]]])])
    b=np.vstack([b,-eta*np.sqrt(qw)[:,None]*
                 (Dz@E[:,0,:]+Rop@E[:,1,:])])
    sol=np.linalg.lstsq(B,b,rcond=None)[0]
    for k,i in enumerate(ids):
        G[i,k,:]=sol[sum(len(j) for j in ids[:k]):sum(len(j) for j in ids[:k+1])]
    req(np.isfinite(G).all() and np.max(abs(G[~support]))==0 and
        np.max(abs(G[rr<1e-12,1,:]))==0,"ghost support/axis/finite check")
    return z,y,E,G

def parse_map(usr,p):
    _,_,g=sp.get_sub(usr,"sn_apply_ghost")
    nz,n=2*p+1,p+1
    M=np.zeros((nz,n,2,2*HN));seen=set()
    pat=rf"data \(sn_map\(i,(\d+),(\d+),(\d+)\),i=1,{nz}\) /\n(.*?) /"
    for m in re.finditer(pat,g,re.S):
        j,k,l=map(int,m.groups()[:3])
        v=[float(t.lower().replace("d","e")) for t in
           re.findall(r"[+-]?\d+\.\d+d[+-]\d+",m.group(4),re.I)]
        req(1<=j<=n and 1<=k<=2 and 1<=l<=2*HN and len(v)==nz and
            (j,k,l) not in seen,"invalid DATA entry")
        M[:,j-1,k-1,l-1]=v
        seen.add((j,k,l))
    req(len(seen)==n*2*2*HN,"incomplete DATA")
    return M

def patch_usr(usr,cfg,model):
    p=cfg["order"];n=p+1;nz=2*p+1;z,y,E,G=model
    if p==8:
        req(np.max(abs(parse_map(usr,8)-G.reshape(17,9,2,10)))<1e-10,
            "P8 DIV_TARGET regression; keep original DATA byte-for-byte")
    else:
        a,b,g=sp.get_sub(usr,"sn_apply_ghost")
        g=sp.once(g,"      real sn_z(17),sn_r(9),sn_map(17,9,2,10)",
            f"      real sn_z({nz}),sn_r({n}),sn_map({nz},{n},2,10)")
        i=g.index("      data sn_z /");j=g.index("      sn_tol=1.0d-8",i)
        M=G.reshape(nz,n,2,10)
        block=sp.fdata("sn_z",z)+sp.fdata("sn_r",y)
        for k in range(10):
            for comp in range(2):
                for jj in range(n):
                    block+=sp.fdata(f"(sn_map(i,{jj+1},{comp+1},{k+1}),i=1,{nz})",
                                    M[:,jj,comp,k])
        req(all(len(line)<=72 for line in block.splitlines()),"Fortran DATA width")
        g=g[:i]+block+"\n"+g[j:]
        req(g.count("sn_i+8*(sn_patch(sn_e)-1)")==2,"ghost index anchors")
        g=g.replace("sn_i+8*(sn_patch(sn_e)-1)",f"sn_i+{p}*(sn_patch(sn_e)-1)")
        usr=usr[:a]+g+usr[b:]
        usr=sp.once(usr,"lx2.ne.lx1.or.lx1.ne.9) then",
                        f"lx2.ne.lx1.or.lx1.ne.{n}) then")
        usr=sp.once(usr,"      if (lx1.ne.9.or.ly1.ne.9.or.lx2.ne.9\n"
                        "     $ .or.ly2.ne.9.or..not.ifaxis.or..not.ifsplit.or.ifstrs)",
                        f"      if (lx1.ne.{n}.or.ly1.ne.{n}.or.lx2.ne.{n}\n"
                        f"     $ .or.ly2.ne.{n}.or..not.ifaxis.or..not.ifsplit.or.ifstrs)")
        usr=sp.once(usr,"     $ lx1.ne.9.or.lx2.ne.9.or.lz1.ne.1) call exitt",
                        f"     $ lx1.ne.{n}.or.lx2.ne.{n}.or.lz1.ne.1) call exitt")
        req(not re.search(r"\b(?:lx1|ly1|lx2|ly2)\.ne\.9\b",usr,re.I),"unported P8 guard")
        req(np.max(abs(parse_map(usr,p)-M))<1e-15,"DATA roundtrip")
    usr=sp.once(usr,"      beta_coeff       = 0.01000000",
                    "      beta_coeff       = "+sp.fnum(cfg["beta"]))
    st=usr.index("      logical function sf_want(sf_step)")
    en=usr.index("      subroutine sf_safety_check",st)
    req(usr[st:en].count("sf_step.eq.")==13,"milestone anchors")
    new=("      logical function sf_want(sf_step)\n"
         "      integer sf_step\n      sf_want=.false.\n"+
         "".join(f"      if (sf_step.eq.{k}) sf_want=.true.\n" for k in cfg["milestones"])+
         "      return\n      end\n\n")
    usr=usr[:st]+new+usr[en:]
    anchor="mod(istep,10000).eq.0 .or. lastep.eq.1))"
    req(usr.count(anchor)==3,"output cadence anchors")
    usr=usr.replace(anchor,f'mod(istep,{cfg["write_interval"]}).eq.0 .or. lastep.eq.1))')
    req(r"\n" not in usr and "subroutine su9u_correct" not in usr and
        "subroutine st9t_source" not in usr,"wrong baseline / literal newline")
    return usr

def patch_inputs(src,cfg,model):
    p=cfg["order"];n=p+1
    size=(src/"SIZE").read_text()
    size=sp.once(size,"parameter (lx1=9)  ! GLL nodes: P=8",
                       f"parameter (lx1={n})  ! GLL nodes: P={p}")
    size=sp.once(size,"parameter (lxd=18)   ! legacy 2*lx1 workspace",
                       f"parameter (lxd={2*n})   ! legacy 2*lx1 workspace")
    req("parameter (lx2=lx1)" in size and "parameter (lpmin=32)" in size,
        "PNPN/32-rank SIZE")
    par=(src/"set.par").read_text()
    par=sp.once(par,"dt = 2.00000000e-05",f'dt = {cfg["dt"]:.8e}')
    par=sp.once(par,"writeInterval = 10000",f'writeInterval = {cfg["write_interval"]}')
    par=sp.once(par,"numSteps = 40000",f'numSteps = {cfg["steps"]}')
    sl=(src/"set.slurm").read_text()
    sl=sp.once(sl,"#SBATCH --job-name=SN9R_COMBINED",f'#SBATCH --job-name=SN9V_{cfg["stage9v_variant"]}')
    sl=sp.once(sl,'echo "SN9R P8_HARMONIC_HN5_DIV_TARGET cold-start, ranks=32"',
                   f'echo "SN9V {cfg["stage9v_variant"]} cold-start, ranks=32"')
    req(sl.count("40000")==3,"SLURM completion/step-count anchors")
    sl=sl.replace("40000",str(cfg["steps"]))
    req("#SBATCH --ntasks=32\n" in sl and "#SBATCH --ntasks-per-node=32\n" in sl and
        not any(re.search(r"(?m)^#SBATCH.*--"+x+r"(?:=|\s)",sl) for x in ("account","qos","partition")),
        "non-default resource request")
    return {"set.usr":patch_usr((src/"set.usr").read_text(),cfg,model),
            "SIZE":size,"set.par":par,"set.slurm":sl}

def preflight(model,c):
    z,y,E,G=model
    pf=sp.cage_geometry(z,y)
    req(pf["extraction_outside_cage"],"candidate cage/extraction overlap")
    metrics=sq.model_metrics(model,c)
    mu=np.cos(np.linspace(0,np.pi,14401))
    v=sp.rotate(sp.trace_matrix(z,y,mu)@((E+G)@c),mu)
    metrics["Un_sample_max"],metrics["Ut_sample_max"]=map(float,np.max(abs(v),axis=0))
    return {"geometry":pf,"fixed_coefficient_target":metrics,
            "scope":"9R frozen coefficients; not predicted coupled accuracy"}

def verify_base(root):
    src=root/NAME
    req(sp.sha(src/"QH_INPUT_SHA256.txt")==MANIFEST,"not the archived 9R32 input manifest")
    rows=sp.verify(src);req(len(rows)==166,"unexpected source input count")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 32","9R incomplete")
    for k,h in BINARY.items():
        req(sp.sha(src/f"set0.f{k//10000:05d}")==h,"9R checkpoint changed")
    bf=root/"bf_reference_t0p4.npz"
    req(bf.is_file(),"missing 9R BF NPZ; do not pass an empty shell path")
    meta=sr.validate_bf(bf)
    req(meta["known_9Q_archive_hash"],"BF reference not the verified archive")
    sp.ACTIVE_HN=HN
    _,_,com,last,rec=sp.coefficient_history(src)
    req(last==40000 and rec<1e-10,"9R coefficient history")
    return src,rows,bf,com

def prepare(args):
    root=args.out
    req(not root.exists(),"output exists; never overwrite")
    src,rows,bf,com=verify_base(args.previous)
    req(len(args.cases)==len(set(args.cases)),"duplicate case selection")
    models={p:target_map(p) for p in {CASES[n][0] for n in args.cases}|{8}}
    # Preserve original P8 data exactly, including tiny numerical roundoff.
    with np.load(src/"sp_ghost_map.npz",allow_pickle=False) as f:
        exact=(f["z"].copy(),f["r"].copy(),f["E"].copy(),f["G"].copy())
    req(np.max(abs(exact[3]-models[8][3]))<1e-10 and
        np.max(abs(parse_map((src/"set.usr").read_text(),8)-exact[3].reshape(17,9,2,10)))<1e-10,
        "archived 9R DIV_TARGET map regression")
    models[8]=exact
    cfgs={n:config(n) for n in args.cases}
    pf={n:preflight(models[c["order"]],com[-1]) for n,c in cfgs.items()}
    patches={n:patch_inputs(src,c,models[c["order"]]) for n,c in cfgs.items()}
    root.mkdir(parents=True)
    configs={}
    for name,c in cfgs.items():
        d=root/name;d.mkdir()
        paths=[rel for _,rel in rows]
        for rel in paths:
            dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst)
        for rel,txt in patches[name].items():(d/rel).write_text(txt)
        z,y,E,G=models[c["order"]];p=c["order"]
        if p!=8:
            np.savez(d/"sp_ghost_map.npz",z=z,r=y,E=E,G=G,
                     sn_map=G.reshape(2*p+1,p+1,2,10),order=p,active_hn=HN,
                     regularization=np.array(sp.LAM),exterior_divergence_weight=sp.LAM[1])
        sp.dump(d/"sv_preflight.json",pf[name]);paths.append("sv_preflight.json")
        conf=json.loads((d/"sf_config.json").read_text());conf.update(c)
        conf.update(geometry_preflight=pf[name]["geometry"],primary_convergence_eligible=True)
        sp.dump(d/"sf_config.json",conf);configs[name]=conf
        (d/"QH_READY").write_text("Stage9V 9R verification; original Physalis cold start\n")
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        sp.write_manifest(d,paths)
        req(sp.sha(d/"ACTIVE_CORE_BK/core/plan4.f")==sp.sha(src/"ACTIVE_CORE_BK/core/plan4.f"),
            "PLAN4 changed")
    refs=[]
    dest=root/"bf_reference_t0p4.npz";shutil.copy2(bf,dest);refs.append(dest)
    grid=sp.common_grid();mu,w=sp.gauss_wall()
    baseline_trace={}
    for k in (20000,40000):
        f=sp.Field(src/f"set0.f{k//10000:05d}")
        req(f.step==k and abs(f.time-k*DT0)<1e-8 and f.n==9 and f.affine and f.word==8,
            "baseline field metadata")
        dest=root/f"reference_9R_t{k:06d}.npz"
        np.savez(dest,grid=grid,data=f.affine_sample(grid[:,:2]),wall=f.wall(mu),
                 mu=mu,w=w,time=f.time,coeff=com[k])
        refs.append(dest)
        baseline_trace[str(k)]=trace_audit(f,models[8],com[k],read_s0(src))
    sp.dump(root/"SV_BASELINE_TRACE.json",baseline_trace);refs.append(root/"SV_BASELINE_TRACE.json")
    with np.load(src/"sp_ghost_map.npz",allow_pickle=False) as x:
        dest=root/"reference_9R_map.npz"
        shutil.copy2(src/"sp_ghost_map.npz",dest);refs.append(dest)
    sp.dump(root/"SV_BASELINE_PREFLIGHT.json",preflight(models[8],com[-1]))
    refs.append(root/"SV_BASELINE_PREFLIGHT.json")
    (root/"SV_REFERENCE_SHA256.txt").write_text("".join(sp.sha(x)+"  "+x.name+"\n" for x in refs))
    sp.dump(root/"QH_PAIR.json",configs)
    (root/"QH_PAIR_READY").write_text(sp.sha(root/"QH_PAIR.json")+"\n")
    check(root)

def check(root):
    req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(bool(cfg) and set(cfg).issubset(CASES),"case list")
    for h,rel in sp.readmanifest(root/"SV_REFERENCE_SHA256.txt"):
        req(sp.sha(root/rel)==h,"reference checksum changed")
    for name,c in cfg.items():
        expected=config(name)
        req(all(c[k]==v for k,v in expected.items()),"case config mismatch")
        d=root/name;sp.verify(d)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        print(name,"CHECKSUM PASS")
    return cfg

def core_pressure(z,r,c,s0):
    """Exactly the frozen HN5 harmonic continuation in 9R sn9n_core_pressure.
    Fixed sphere pressure-frame shift is zero; constant gauge treated separately."""
    s=np.hypot(z,r)
    out=np.zeros_like(s)
    ext=s>=s0
    if np.any(ext):out[ext]=sp.lamb(z[ext],r[ext],c,True)[:,2]
    m=(s<s0)&(s>1e-12)
    mu=z[m]/s[m]
    for n,(P,F) in enumerate(np.asarray(c).reshape(-1,2),1):
        Y=np.sqrt((2*n+1)/(4*np.pi))*sp.Legendre.basis(n)(mu)
        coef=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        out[m]+=(P*s[m]**n+coef*(s[m]/s0)**n*s0**(-n-1))*Y*sp.NU**2/sp.A**2
    return out

def trace_audit(field,model,c,s0):
    """Read-only decomposition using actual GLL-output polynomial evaluated
    at native axisymmetric GLL/GLJ nodes of the two cut elements.
    No inferred residual from a .usr target is used as the CFD solution.
    Interior/exterior partition is geometric; this is not a discrete PDE
    residual, and exterior includes existing velocity cage nodes.
    Coefficients are the current committed values, not assumed same-time
    enforced values; coupling-lag discrepancy is included.
    """
    z,y,E,G=model;p=len(y)-1
    req(field.n==p+1 and field.affine,"trace basis mismatch")
    mu,w=sp.gauss_wall();M=sp.trace_matrix(z,y,mu)
    Z,R=np.meshgrid(z,y,indexing="ij")
    zz,rr=Z.ravel(),R.ravel()
    ss=np.hypot(zz,rr)
    inside=ss<1-1e-12
    target_u=(E+G)@np.asarray(c).ravel()
    target_p=core_pressure(zz,rr,np.asarray(c).ravel(),s0)
    act=np.zeros((len(zz),3));cnt=np.zeros(len(zz))
    local=[]
    for start,eid in [(0,72),(p,73)]:
        iz=np.arange(start,start+p+1)
        ids=(iz[:,None]*len(y)+np.arange(len(y))[None,:]).ravel()
        k=field.lookup[eid]
        val=field._affine_eval(np.full(len(ids),k),sp.A*zz[ids],sp.A*rr[ids])[:,:3]
        act[ids]+=val;cnt[ids]+=1
        local.append((ids,val))
    act/=cnt[:,None]
    shared=max(float(np.max(abs(val-act[ids]))) for ids,val in local)
    # Same continuous polynomial at shared element faces: fail if not.
    req(shared<1e-8,"cut element shared-node mismatch")
    pd=act[:,2]-target_p
    pg=float(np.mean(pd[inside]));pd-=pg
    ud=act[:,:2]-target_u
    meanfree=lambda x:x-np.average(x,weights=w)
    uv=sp.rotate(M@target_u,mu)
    ui=sp.rotate(M@(ud*inside[:,None]),mu)
    ue=sp.rotate(M@(ud*(~inside)[:,None]),mu)
    L=sp.lamb(mu,np.sqrt(1-mu*mu),c,True)[:,2]
    pm=meanfree(M@target_p-L)
    pi=meanfree(M@(pd*inside));pe=meanfree(M@(pd*(~inside)))
    actual=field.wall(mu)
    av=sp.rotate(actual[:,:2],mu)
    pp=meanfree(actual[:,2]-L)
    closure_u=float(np.max(abs(av-uv-ui-ue)))
    closure_p=float(np.max(abs(pp-pm-pi-pe)))
    req(max(closure_u,closure_p)<1e-8,"native trace decomposition did not close")
    pair=lambda v:{"Un":sp.wrms(v[:,0],w),"Ut":sp.wrms(v[:,1],w)}
    coeffs=lambda x:[float(np.sum(w*x*np.sqrt(2*n+1)*sp.Legendre.basis(n)(mu))/w.sum())
                     for n in range(1,13)]
    return {"scope":"frozen committed coefficient reference; geometric exterior includes cage; gauge-free pressure",
            "pressure_core_s0":float(s0),"native_unique_nodes":len(zz),
            "interior_nodes":int(inside.sum()),"shared_node_max_error":shared,
            "velocity_model_RMS":pair(uv),"velocity_interior_discrepancy_RMS":pair(ui),
            "velocity_exterior_discrepancy_RMS":pair(ue),"actual_velocity_RMS":pair(av),
            "velocity_trace_closure_max":closure_u,
            "pressure_representation_RMS":sp.wrms(pm,w),
            "pressure_interior_discrepancy_RMS":sp.wrms(pi,w),
            "pressure_exterior_discrepancy_RMS":sp.wrms(pe,w),
            "actual_pressure_minus_Lamb_RMS":sp.wrms(pp,w),"pressure_trace_closure_max":closure_p,
            "pressure_mode_SEM_minus_Lamb":coeffs(pp),
            "pressure_mode_model_minus_Lamb":coeffs(pm),
            "pressure_mode_exterior_discrepancy":coeffs(pe),
            "note":"RMS terms are not additive; use signed field decomposition."}

def pressure_harmonics(candidate,bf):
    with np.load(candidate,allow_pickle=False) as c,np.load(bf,allow_pickle=False) as b:
        mu,w=b["mu"],b["w"]
        req(abs(float(c["time"])-float(b["time"]))<1e-8 and
            np.allclose(c["mu"],mu,rtol=1e-10,atol=2e-13),"pressure harmonic comparison coordinates/time")
        v,_=sp.wall_values(c["wall"],mu,w)
        vbf,_=sp.wall_values(b["wall"],mu,w)
        L,_=sp.lamb_wall(mu,c["coeff"].ravel(),w)
        errors={"SEM_minus_BF":v[:,2]-vbf[:,2],
                "SEM_minus_Lamb":v[:,2]-L[:,0],
                "Lamb_minus_BF":L[:,0]-vbf[:,2]}
        result={}
        for name,err in errors.items():
            coeffs=[float(np.sum(w*err*np.sqrt(2*n+1)*sp.Legendre.basis(n)(mu))/w.sum())
                    for n in range(1,13)]
            rms=sp.wrms(err,w)
            result[name]={"rms_Pa":rms,"relative_to_BF_pressure_rms":rms/max(sp.wrms(vbf[:,2],w),1e-30),
                          "modes_1_to_12_Pa":coeffs,
                          "n2_n4_energy_fraction":(coeffs[1]**2+coeffs[3]**2)/max(rms*rms,1e-30)}
        return result

def read_s0(d):
    v=(d/"stage37_cage_audit.dat").read_text().splitlines()[-1].split()
    req(v[-1]=="PASS" and float(v[8])>0 and abs(float(v[1])-1.14)<1e-10,
        "runtime cage geometry did not pass")
    return float(v[6])

def analyze(args):
    root=args.out;cfg=check(root)
    report=root/"stage9v_analysis"
    req(not report.exists(),"analysis exists; preserve earlier analysis before repeating")
    report.mkdir()
    sp.ACTIVE_HN=HN
    bf=root/"bf_reference_t0p4.npz"
    result={"scope":"9R temporal/spatial verification; no new momentum operator",
            "BF_reference":sr.validate_bf(bf),"cases":{}}
    result["9R_BF"]=sr.compare(root/"reference_9R_t020000.npz",bf,report,"9R")
    result["9R_BF"]["pressure_harmonics"]=pressure_harmonics(root/"reference_9R_t020000.npz",bf)
    result["9R_trace"]=json.loads((root/"SV_BASELINE_TRACE.json").read_text())
    for name,cfg1 in cfg.items():
        d=root/name;out=report/name
        try:
            p=cfg1["order"];dt=cfg1["dt"];steps=cfg1["steps"]
            r=sp.case_audit(d,p,dt,steps,out,expected_beta=cfg1["beta"],ranks=RANKS)
            _,raw,com,last,_=sp.coefficient_history(d)
            r["coupling_lag_checkpoints"]={}
            for t in (.002,.02,.2,.4,.8):
                k=int(round(t/dt))
                if k>last:continue
                r["coupling_lag_checkpoints"][str(t)]={
                    "step":k,
                    "raw_minus_previous_committed_rel":float(np.linalg.norm(raw[k]-com[k-1])/max(1.,np.linalg.norm(com[k-1]))),
                    "committed_increment_rel":float(np.linalg.norm(com[k]-com[k-1])/max(1.,np.linalg.norm(com[k-1]))),
                    "scope":"temporal update lag, not same-time fully converged fixed-point residual"}
            fields=sp.read_checkpoints(d,p,dt)
            with np.load(d/"sp_ghost_map.npz",allow_pickle=False) as f:
                model=tuple(f[k].copy() for k in ("z","r","E","G"))
            for k in (steps//2,steps):
                path=out/f"native_t{k:06d}.npz"
                if not path.is_file():continue
                ref=root/f"reference_9R_t{20000 if k==steps//2 else 40000:06d}.npz"
                with np.load(path,allow_pickle=False) as x,np.load(ref,allow_pickle=False) as y:
                    req(np.allclose(x["grid"],y["grid"],rtol=1e-10,atol=2e-13),"common coordinates")
                    r["checkpoints"][str(k)]["difference_vs_9R"]=sp.region_errors(x["grid"],x["data"],y["data"])
                if k==steps//2:
                    r["BF_comparison"]=sr.compare(path,bf,out,name)
                    r["BF_comparison"]["pressure_harmonics"]=pressure_harmonics(path,bf)
                try:
                    r["checkpoints"][str(k)]["trace_decomposition"]=trace_audit(
                        sp.Field(fields[k]),model,com[k],read_s0(d))
                except Exception as e:
                    r["checkpoints"][str(k)]["trace_decomposition_error"]=str(e)
            result["cases"][name]=r;sp.dump(out/"case_audit.json",r)
        except Exception as e:
            result["cases"][name]={"error":str(e),"traceback":traceback.format_exc()}
    # Paired differences at the same physical times, not BF convergence proof.
    pairs=[]
    for dt,orders in ((1e-5,(8,)),(5e-6,(8,10,12))):
        names=[n for n,c in cfg.items() if c["dt"]==dt and c["order"] in orders]
        names.sort(key=lambda n:cfg[n]["order"])
        if dt==1e-5:names=["9R"]+names
        for l,r in zip(names,names[1:]):
            pairs.append((l,r))
    if "P8_R_DT10" in cfg and "P8_R_DT05" in cfg:pairs.append(("P8_R_DT10","P8_R_DT05"))
    result["paired_velocity_differences"]=[]
    for l,r in pairs:
        row={"from":l,"to":r}
        for physical in (.4,.8):
            def getpath(n):
                if n=="9R":return root/f"reference_9R_t{int(round(physical/DT0)):06d}.npz"
                return report/n/f'native_t{int(round(physical/cfg[n]["dt"])):06d}.npz'
            if getpath(l).is_file() and getpath(r).is_file():
                with np.load(getpath(l)) as x,np.load(getpath(r)) as y:
                    row[str(physical)]=sp.region_errors(y["grid"],x["data"],y["data"])
        result["paired_velocity_differences"].append(row)
    sp.dump(report/"stage9v_audit.json",result)
    print(report/"stage9v_audit.json")

def collect(args):
    # Full archive or independent per-case archive: preserve every original
    # collector input/diagnostic/field, with no build-tree duplicates.
    root=args.out.resolve();cfg=check(root)
    archive=args.archive.resolve()
    req(not archive.exists() and root not in archive.parents,"archive must be new and outside case root")
    if args.case is not None:req(args.case in cfg,"unknown collected case")
    with tarfile.open(archive,"x:gz",compresslevel=4) as t:
        for p in sorted(root.rglob("*")):
            rel=p.relative_to(root)
            if args.case:
                if rel.parts[0] in cfg and rel.parts[0]!=args.case:continue
                if len(rel.parts)>1 and rel.parts[0]=="stage9v_analysis" and rel.parts[1] in cfg and rel.parts[1]!=args.case:continue
            if any(x in (".nek_qh","obj","__pycache__") for x in rel.parts):continue
            if not p.is_file() or p.is_symlink() or p.name=="nek5000":continue
            t.add(p,arcname=str(Path(root.name)/rel),recursive=False)
        for p in sorted(Path(__file__).resolve().parent.iterdir()):
            if p.is_file() and p.suffix in (".py",".sh",".txt",".json"):
                t.add(p,arcname=str(Path("Stage9V")/p.name),recursive=False)
    print("Archive:",archive)

def main():
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest="mode",required=True)
    p=sub.add_parser("prepare");p.add_argument("--previous",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--cases",nargs="+",choices=tuple(CASES),default=list(CASES))
    p=sub.add_parser("check");p.add_argument("--out",type=Path,required=True)
    p=sub.add_parser("analyze");p.add_argument("--out",type=Path,required=True)
    p=sub.add_parser("collect");p.add_argument("--out",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True);p.add_argument("--case",choices=tuple(CASES))
    args=ap.parse_args()
    if args.mode=="prepare":prepare(args)
    elif args.mode=="check":check(args.out)
    elif args.mode=="analyze":analyze(args)
    else:collect(args)
if __name__=="__main__":main()
