#!/usr/bin/env python3
"""Stage 8I: paired Q48/QE8 full Original Physalis validation (40000 steps, 16 MPI).
Derived from the archived, passed Stage8H V3 generator. No solver changes.
Default Slurm account/QoS/partition; fresh cold starts. Requires NumPy.
Full execution PASS is not BF physical validation or production approval.
"""
import argparse, csv, hashlib, json, math, os, re, shutil, subprocess, sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre

N13_SHA = "ce4d8a21c24375f97c566057d5cf1bf399a77b9eb32bde5ac085e57258c0fb62"
N13_PAR_SHA = "baadc83c0821444e55ed4e47201ba3396be4f6d0ed47ef8d39effd101b6193f2"
N13_SIZE_SHA = "3cde0d681f9f6b7ac926fd3feba048cd8ed4293e482928c4cd602351bd767e29"
N13_HISTORY_SHA = "f5baf0a89f35c2d6660d6c7bc2d39b6c5deb1103b6880dafa2f85513a57999bd"
G_CANDIDATE_SHA = "839b90e5730d5ff620927c45406910f663cb118f0a278d31ce8e78dfa7f57e7f"
G_MANIFEST_SHA = "73980f7015116886d05982e8066df6124b23aa80004dd2f785416d4556959dfc"
G_AUDIT_SHA = "c03409ebd994d2b65120cf37527463045ef28eaf9b604e6ca8f0f48045823a60"
A=.005
NU=1e-4
MU=1e-4
Q=1.14
DT=2e-5
BETA=.01
# Proposed smoke-test criteria, NOT a physical validation standard.
REPLAY_TOL=1e-10
CONTROL_TOL=1e-3
CFL_MAX=.5
# A deliberately loose regression guard: investigate gross worsening, do not
# require an unphysical zero interpolated SEM wall velocity.
REG_FACTOR=2.
REG_FLOOR=1e-8
FULL_STEPS=40000
RANKS=16
PRIOR_AUDIT_SHA="785f327b26d08772d7041396bc2cd268914d0b7f36ea6795cb5f7975ff307096"
PRIOR_PAIR_SHA="1158ee48a0559dec65be6002c77a2b1fa89644315338333f2f89fbe8c5e563c4"
PRIOR_MANIFEST_SHA={"Q48":"ddfd4a324278f2212cf5ce09fb2523ad2f7ad9b593aac48794fca21a690b1aa1",
                    "QE8":"881db9fff6cae9b71e5d1992c91460160e99bd31ac073d8e0783e9cdbaff7fdf"}
VALIDATED_USR_SHA={"Q48":"19d229909b7e0ea3f4f6025affc6ea375439b14980654cd1dccfeeaf1b8e02c1",
                   "QE8":"14045fc5ee302d9200564675c2bfb6b5bdc17b9a99918d74e96bb4cbfa6a0158"}

def mat(n,r):
 a=1/r
 ap=(1-.5*n*(2*n-1)/(n+1)*a**(2*n+1))*r**n
 bp=-n*(2*n-1)*(2*n+1)/(n+1)*a**(n+1)
 au=.25*n*(2*(n+3)/(2*n+3)+(n-2-n*(2*n+1)/(2*n+3)*a*a)*a**(2*n+1))*r**(n+1)
 bu=n*(n+1+.5*((n-2)*(2*n+1)*r*r-n*(2*n-1))*a**(2*n+1))*r**(n-1)
 ar=n/(2*(2*n+3))*r**(n+1)-.25*n*r**(-n)+.25*n*(2*n+1)/(2*n+3)*r**(-n-2)
 br=n*r**(n-1)-.5*n*(2*n+1)*r**(-n)+.5*n*(2*n-1)*r**(-n-2)
 return np.array([[ap,bp],[au,bu],[ar,br]])


def basis(x,n):
    l=Legendre.basis(n)
    f=np.sqrt((2*n+1)/(4*np.pi))
    return f*l(x),-f*np.sqrt(1-x*x)*l.deriv()(x)

def moments(x,w,z,r,p,n):
    y,dy=basis(x,n)
    st=np.sqrt(1-x*x)
    ut=-z*st+r*x
    un=z*x+r*st
    return 2*np.pi*np.array([
        A*A/(MU*NU)*np.dot(w*y,p-np.average(p,weights=w)),
        A/NU*np.dot(w*dy,ut),
        A/NU*np.dot(w*y,un)])

def field(x,c,q):
    p=np.zeros_like(x); ut=p.copy(); un=p.copy()
    for n,v in enumerate(c,1):
        y,dy=basis(x,n)
        m=mat(n,q)@v
        p+=MU*NU/A**2*m[0]*y
        ut+=NU/A*m[1]/(n*(n+1))*dy
        un+=NU/A*m[2]*y
    st=np.sqrt(1-x*x)
    return np.column_stack((un*x-ut*st,un*st+ut*x,p))

def selftest():
    x,w=leggauss(48)
    c=np.random.default_rng(41).normal(size=(8,2))*100
    f=field(x,c,Q)
    err=max(np.linalg.norm(np.linalg.solve(mat(n,Q)[:2],
         moments(x,w,*f.T,n)[:2])-c[n-1]) for n in range(1,9))
    radial=max(abs((mat(n,Q)@c[n-1])[2]-moments(x,w,*f.T,n)[2])
               for n in range(1,9))
    wall=np.max(abs(field(x,c,1.)[:,:2]))
    assert err<1e-8 and radial<1e-8 and wall<1e-10
    return dict(coefficient_max_abs=float(err),radial_moment_max_abs=float(radial),
                wall_velocity_max_abs=float(wall))

def rms(w,x):
    return float(np.sqrt(np.dot(w,x*x)/sum(w)))

def metrics(x,w,f,pred):
    d=f-pred
    d[:,2]-=np.average(d[:,2],weights=w)
    st=np.sqrt(1-x*x)
    return dict(velocity_rms=float(np.sqrt(np.dot(w,np.sum(d[:,:2]**2,axis=1))/sum(w))),
                radial_rms=rms(w,d[:,0]*x+d[:,1]*st),
                tangential_rms=rms(w,-d[:,0]*st+d[:,1]*x),
                pressure_gf_rms=rms(w,d[:,2]))


def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

def read_table(p,n):
    if p.stat().st_size==0:return np.empty((0,n))
    d=np.loadtxt(p,ndmin=2)
    if d.shape[1]!=n or not np.isfinite(d).all(): raise ValueError("bad table "+str(p))
    return d


def coeff(x,w,f):
    return np.array([np.linalg.solve(mat(n,Q)[:2],moments(x,w,*f.T,n)[:2]) for n in range(1,4)])


def wall(c):
    x,w=leggauss(128);st=np.sqrt(1-x*x);area=2*np.pi*A*A*w
    p=field(x,c,1.)[:,2];p-=np.average(p,weights=w)
    dh=5e-5
    v=sum(k*field(x,c,1+i*dh)[:,:2] for i,k in enumerate([-25,48,-36,16,-3]))/(12*dh*A)
    tau=MU*(-st*v[:,0]+x*v[:,1]);normal=2*MU*(x*v[:,0]+st*v[:,1])
    den=.5*np.pi*A*A
    cp=float(np.dot(area,-p*x)/den);cv=float(np.dot(area,normal*x-tau*st)/den)
    return p,tau,{"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}

def rel(a,b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))


def require(ok, message):
    if not ok:
        raise ValueError(message)

def verify(p, expected):
    require(p.is_file(), f"missing input {p}")
    require(sha(p)==expected, f"SHA256 mismatch: {p}")

def read_manifest(p):
    items={}
    for line in p.read_text().splitlines():
        h,n=line.split(maxsplit=1)
        relpath=Path(n)
        require(re.fullmatch(r"[0-9a-f]{64}",h) and not relpath.is_absolute()
                and ".." not in relpath.parts and n not in items,
                f"bad manifest line: {line}")
        items[n]=h
    return items

def write_manifest(root, path):
    files=[p for p in root.rglob("*") if p.is_file() and p!=path]
    path.write_text("".join(f"{sha(p)}  {p.relative_to(root).as_posix()}\n"
                           for p in sorted(files)))

def check_manifest(root):
    for n,h in read_manifest(root/"QH_INPUT_SHA256.txt").items():
        verify(root/n,h)

def replace_once(s, old, new):
    require(s.count(old)==1, f"source anchor missing or repeated: {old[:90]}")
    return s.replace(old,new,1)

DIAG_OLD="""      if (istep.eq.1 .or.
     $    (istep.gt.0 .and.
     $    (mod(istep,1000).eq.0 .or. lastep.eq.1)))
     $    call stage37_write_convergence_history"""
DIAG_NEW="""      if (istep.gt.0) call stage37_write_convergence_history"""

SAMPLE_OLD="      if (nid.eq.0.and.(istep.le.10.or.\n     $    mod(istep,1000).eq.0.or.lastep.eq.1)) then\n         open(newunit=ne_unit,file='ne_samples"
SAMPLE_NEW="      if (nid.eq.0.and.(istep.le.10.or.\n     $    mod(istep,100).eq.0.or.lastep.eq.1)) then\n         open(newunit=ne_unit,file='ne_samples"

def instrument(s):
    # The existing writer only emits the current state; no new solve,
    # interpolation, or update of any common block is inserted.
    return replace_once(replace_once(s,DIAG_OLD,DIAG_NEW),SAMPLE_OLD,SAMPLE_NEW)

def set_steps(par,steps):
    require(not re.search(r"(?im)^\s*startFrom\s*=",par),
            "This test must use N13 cold-start, not field restart")
    require(re.search(r"(?im)^\s*timeStepper\s*=\s*BDF2\s*$",par)
            and re.search(r"(?im)^\s*dt\s*=\s*2\.0e-5\s*$",par),
            "Unexpected BDF/dt")
    par=replace_once(par,"numSteps = 40000",f"numSteps = {steps}")
    require(steps==FULL_STEPS and "writeInterval = 10000" in par,
            "full run must preserve N13 checkpoint cadence")
    return par

def core_choice(n13,explicit):
    if explicit:
        p=Path(explicit).resolve()
        require(p.is_dir() and (p/"induct.f").is_file(),
                "--core must point to N13's actual core directory")
        return p
    candidates=[*n13.glob(".nek*/core"),*n13.glob("ACTIVE_CORE*/core"),
                n13/"core"]
    # Prioritize the actual case-private .nek tree used by the original run.
    private=sorted({p.resolve() for p in n13.glob(".nek*/core")
                    if (p/"induct.f").is_file()})
    viable=private or sorted({p.resolve() for p in candidates
                              if (p/"induct.f").is_file()})
    if len(viable)!=1:
        raise ValueError("Could not identify a unique original N13 core. "
                         "Use --core PATH_TO_ORIGINAL_N13_CORE; candidates: "
                         +repr([str(x) for x in viable]))
    return viable[0]

def source_core_audit(core,known):
    # Compare with the verified 8G core, but use the ORIGINAL N13 private
    # core for actual time stepping. A difference is recorded, not hidden.
    required={n.removeprefix("ACTIVE_CORE_BK/core/"):h
              for n,h in known.items() if n.startswith("ACTIVE_CORE_BK/core/")}
    require(bool(required),"8G core manifest absent")
    missing=[]; different=[]
    for name,h in required.items():
        p=core/name
        if not p.is_file(): missing.append(name)
        elif sha(p)!=h: different.append(name)
    require(not missing, "Original core missing known source dependencies: "+repr(missing))
    # Verified against the supplied original N13 core archive.
    induct=core/"induct.f"
    require(sha(induct)=="3dace10cb6d0def73083dc29dfd5376e7359a606b727b031110822612a17c273",
            "Original induct.f differs from the inspected N13 archive")
    text=induct.read_text()
    before="      call q6d_vel('PCORR_BEFORE',ux,uy,uz)"
    after="      call q6d_vel('PCORR_AFTER',ux,uy,uz)"
    correction="      call opadd2cm (ux ,uy ,uz ,dv1,dv2,dv3, dtb )"
    require(text.count(before)==text.count(after)==text.count(correction)==1,
            "Pressure correction anchors not unique")
    require(text.index(before)<text.index(correction)<text.index(after),
            "Unexpected pressure correction ordering")
    require(not re.search(r"(?im)^ +call +es_audit\s*\(",text),
            "Original induct.f already instrumented")
    allcore="\n".join(p.read_text(errors="replace") for p in core.glob("*.f"))
    require(re.search(r"(?i)\bcall\s+physalis_post_plan3_hook\s*\(",allcore),
            "Original core lacks the actual post-PLAN3 Physalis update hook")
    patched=instrument_core_text(text)
    return {"core_path":str(core),"8G_core_file_count":len(required),
            "different_from_8G_core":different,
            "original_induct_sha256":sha(induct),
            "instrumented_induct_sha256":hashlib.sha256(patched.encode()).hexdigest(),
            "original_velocity_hooks":[{"file":"induct.f","routine":"q6d_vel","phase":p}
                                      for p in ("PCORR_BEFORE","PCORR_AFTER")],
            "surface_hooks":[{"file":"induct.f","routine":"es_audit","phase":p,
                              "origin":"added to both private copies"}
                             for p in ("PCORR_BEFORE","PCORR_AFTER")],
            "required_surface_phases":["PCORR_BEFORE","PCORR_AFTER"],
            "core_source_claim":"Original N13 private core selected on HPC; "
                                "historical runtime core identity requires provenance/control replay."}

def instrument_core_text(text):
    before="      call q6d_vel('PCORR_BEFORE',ux,uy,uz)"
    after="      call q6d_vel('PCORR_AFTER',ux,uy,uz)"
    b="      call es_audit('PCORR_BEFORE',ux,uy)"
    a="      call es_audit('PCORR_AFTER',ux,uy)"
    require(text.count(before)==text.count(after)==1,
            "Pressure correction hook anchors not unique")
    require(b not in text and a not in text,"Duplicate surface instrumentation")
    patched=text.replace(before,b+"\n"+before,1).replace(after,after+"\n"+a,1)
    require(patched.replace(b+"\n","",1).replace(a+"\n","",1)==text,
            "Core patch is not purely additive")
    return patched

def slurm_text(steps):
    # Same compiler/MPI environment as the successful Stage8G job.
    return f"""#!/usr/bin/env bash
#SBATCH --job-name=QI{steps}
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --ntasks-per-node=16
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
set -euo pipefail
cd "${{SLURM_SUBMIT_DIR:?}}"
fail() {{ echo "FATAL QH: $*" >&2; exit 2; }}
test -s QH_READY && test -s ../QH_PAIR_READY || fail "paired prepare incomplete"
[[ "${{SLURM_NTASKS:-0}}" == "16" ]] || fail "requires exactly 16 MPI tasks"
printf '%s  %s\\n' "$(cat ../QH_PAIR_READY)" "../QH_PAIR.json" | sha256sum -c -
if [[ -e .nek_qh || -e nek5000 || -e ne_coeff_history.dat || -e QH_COMPLETE ]]; then
    fail "not a fresh case; create a new output directory"
fi
test ! -e STAGE35AD_RESTART_ON || fail "restart marker forbidden"
test ! -e audit_snapshot.fld || fail "frozen restart not permitted"
grep -Eq '^numSteps[[:space:]]*=[[:space:]]*{steps}[[:space:]]*$' set.par || fail "wrong numSteps"
grep -Eq '^[[:space:]]*parameter[[:space:]]*\\([[:space:]]*lpmin[[:space:]]*=[[:space:]]*16[[:space:]]*\\)' SIZE || fail "lpmin mismatch"
sha256sum -c QH_INPUT_SHA256.txt > qh_input_check.log
if command -v module >/dev/null 2>&1; then
    module purge || true
    module load ufrc || true
    module load gcc/14.2 2>/dev/null || module load gcc/14.2.0
    module load openmpi/5.0.10
fi
export OMPI_MCA_coll_hcoll_enable=0
export FC="mpifort -mcmodel=large"
export LD="mpifort -mcmodel=large"
export CC="mpicc"
export FFLAGS="-fallow-argument-mismatch -std=legacy -w"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NEK_BASE="${{NEK_BASE:-/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}}"
[[ -x "$NEK_BASE/bin/makenek" ]] || fail "invalid NEK_BASE=$NEK_BASE"
case_dir="$(pwd)"
PRIVATE_NEK="$case_dir/.nek_qh"
mkdir -p "$PRIVATE_NEK"
for item in "$NEK_BASE"/*; do
    b="$(basename "$item")"
    [[ "$b" == "run" || "$b" == "core" ]] && continue
    ln -s "$item" "$PRIVATE_NEK/$b"
done
cp -a ACTIVE_CORE_BK/core "$PRIVATE_NEK/core"
export NEK_SOURCE_ROOT="$PRIVATE_NEK"
mkdir -p obj
printf 'set\\n%s/\\n' "$case_dir" > SESSION.NAME
echo "QI original Physalis cold-start, steps={steps}, ranks=16"
( flock -x 9; echo N | bash ./makenek set ) 9>"$NEK_BASE/.nekphysalis_build.lock" 2>&1 | tee qh_build.log
[[ -x ./nek5000 ]] || fail "build failed"
mpi_list="$(srun --mpi=list 2>&1 || true)"
if grep -q pmix_v4 <<<"$mpi_list"; then
    srun --mpi=pmix_v4 -n 16 ./nek5000 2>&1 | tee qh_runtime.log
elif grep -q pmix <<<"$mpi_list"; then
    srun --mpi=pmix -n 16 ./nek5000 2>&1 | tee qh_runtime.log
else
    mpiexec -np 16 ./nek5000 2>&1 | tee qh_runtime.log
fi
grep -qi 'run successful: dying' qh_runtime.log || fail "Nek did not report normal termination"
grep -Eq 'Number of MPI ranks[[:space:]]*:[[:space:]]*16([[:space:]]|$)' qh_runtime.log || fail "runtime rank count mismatch"
test -s ne_coeff_history.dat || fail "missing live coefficient history"
test -s es_surface_history.dat || fail "missing live wall/PCORR diagnostics"
test -s stage37_convergence_history.dat || fail "missing convergence history"
printf '%s\\n' '{steps} 16' > QH_COMPLETE
"""

def history(d,n):
    require(d.shape==(3*(n+1),8),f"expected {3*(n+1)} coefficient rows, got {d.shape}")
    require(np.array_equal(d[:,0],np.repeat(np.arange(n+1),3))
            and np.array_equal(d[:,1],np.tile([1,2,3],n+1)),
            "coefficient history has missing, duplicate or out-of-order updates")
    require(np.max(abs(d[:,2]-DT*d[:,0]))<=1e-10,"wrong coefficient time")
    require(np.max(abs(d[:,3]-BETA))<=1e-13,"unexpected relaxation")
    raw=d[:,4:6].reshape(n+1,3,2)
    commit=d[:,6:8].reshape(n+1,3,2)
    prev=np.concatenate([np.zeros((1,3,2)),commit[:-1]])
    resid=commit-((1-BETA)*prev+BETA*raw)
    error=float(np.max(np.linalg.norm(resid,axis=(1,2))/
                       np.maximum(np.linalg.norm(commit,axis=(1,2)),1.)))
    require(error<=REPLAY_TOL,f"under-relaxation replay failed: {error}")
    return raw,commit,error

def verify_previous(p,steps):
    require(steps==FULL_STEPS and p is not None,
            "Full run requires --prior pointing to the passed 1000-step V3 pair")
    root=Path(p).resolve()
    report=root/"qh_audit.json"
    verify(report,PRIOR_AUDIT_SHA)
    verify(root/"QH_PAIR.json",PRIOR_PAIR_SHA)
    d=json.loads(report.read_text())
    meta=json.loads((root/"QH_PAIR.json").read_text())
    require(d.get("steps")==1000 and d.get("short_run_pass") is True
            and d.get("Q48_control_pass") is True and meta.get("ranks")==8,
            "previous 1000-step V3 pair must PASS")
    for label in ("Q48","QE8"):
        case=root/label
        verify(case/"QH_INPUT_SHA256.txt",PRIOR_MANIFEST_SHA[label])
        verify(case/"set.usr",VALIDATED_USR_SHA[label])
        check_manifest(case)
        marker=read_table(case/"QH_COMPLETE",2)
        require(marker.shape==(1,2) and np.array_equal(marker[0],[1000,8]),
                "prior job completion mismatch")
    return {"path":str(report),"sha256":sha(report),"steps":1000,
            "validated_usr_sha":VALIDATED_USR_SHA}


def prepare(args):
    n13=args.n13.resolve();g=args.stage8g.resolve();out=args.out.resolve()
    require(not out.exists(),"output must be a fresh directory")
    require(all(out!=p and out not in p.parents and p not in out.parents
                for p in (n13,g)),"output overlaps immutable input directory")
    prior=verify_previous(args.prior,args.steps)
    prior_root=Path(args.prior).resolve()
    require(out!=prior_root and out not in prior_root.parents and
            prior_root not in out.parents,"output overlaps validated prior pair")
    for p,h in ((n13/"set.usr",N13_SHA),(n13/"set.par",N13_PAR_SHA),
                (n13/"SIZE",N13_SIZE_SHA),(n13/"ne_coeff_history.dat",N13_HISTORY_SHA),
                (g/"QG_INPUT_SHA256.txt",G_MANIFEST_SHA),
                (g/"qg_audit.json",G_AUDIT_SHA),
                (g/"CANDIDATE_N13_QE8.usr",G_CANDIDATE_SHA)):
        verify(p,h)
    ga=json.loads((g/"qg_audit.json").read_text())
    require(ga["live_update_pass"] and ga["can_start_short_run_design"]
            and not ga["ready_for_production"],"8G did not pass")
    known=read_manifest(g/"QG_INPUT_SHA256.txt")
    for name in ("set.re2","set.ma2","STAGE12","makenek",
                 "qg_expected_Q48.dat","qg_expected_QE8.dat"):
        verify(g/name,known[name])
    verify(n13/"set.re2",known["set.re2"])
    if (n13/"STAGE12").exists(): verify(n13/"STAGE12",known["STAGE12"])
    # Restore original N13 map, verified to be byte-identical to Stage8G.
    verify(n13/"set.ma2",known["set.ma2"])
    n13_map_sha=sha(n13/"set.ma2")
    core=core_choice(n13,args.core)
    core_info=source_core_audit(core,known)
    require(out!=core and out not in core.parents and core not in out.parents,
            "output overlaps original core")
    source0=(n13/"set.usr").read_text()
    source1=(g/"CANDIDATE_N13_QE8.usr").read_text()
    usrs={"Q48":instrument(source0),"QE8":instrument(source1)}
    require(usrs["Q48"].replace(DIAG_NEW,DIAG_OLD,1).replace(SAMPLE_NEW,SAMPLE_OLD,1)==source0
            and usrs["QE8"].replace(DIAG_NEW,DIAG_OLD,1).replace(SAMPLE_NEW,SAMPLE_OLD,1)==source1,
            "unexpected shared diagnostic patch")
    for label,src in usrs.items():
        require(hashlib.sha256(src.encode()).hexdigest()==VALIDATED_USR_SHA[label],
                f"{label} Fortran source differs from passed 1000-step case")
    for s in usrs.values():
        require("phys_replay_enabled=0" in s and "stage23_freeze = 0" in s,
                "unexpected frozen/replay driver")
        for inc in set(re.findall(r"(?im)^\s*include\s*'([^']+)'",s)):
            if inc not in ("SIZE","STAGE12"):
                require((core/inc).is_file(),f"missing include {inc}")
    par=set_steps((n13/"set.par").read_text(),args.steps)
    size=(n13/"SIZE").read_text()
    require(re.search(r"(?im)^[ \t]*parameter[ \t]*\([ \t]*lpmin[ \t]*=[ \t]*16[ \t]*\)",size),
            "original N13 SIZE does not have lpmin=16")
    require(par==(n13/"set.par").read_text(),"full par must exactly match N13")
    ref=read_table(n13/"ne_coeff_history.dat",8)
    ref=ref[ref[:,0]<=args.steps]
    history(ref,args.steps)
    out.mkdir(parents=True)
    meta={"steps":args.steps,"dt":DT,"ranks":16,"scope":"paired full cold-start original Physalis; not exact continuation",
          "source_n13":str(n13),"source_stage8g":str(g),
          "n13_sha":N13_SHA,"candidate_sha":G_CANDIDATE_SHA,
          "core":core_info,"original_ma2_sha":n13_map_sha,
          "used_original_N13_ma2_sha":n13_map_sha,
          "previous_gate":prior,"only_physics_difference":"Q48 vs QE8 extraction quadrature",
          "shared_diagnostic_change":"stage37 writer every step; extraction sample every 100 steps plus startup; es_audit before/after pressure correction in both copied cores",
          "ready_for_production":False}
    (out/"QH_PAIR.json").write_text(json.dumps(meta,indent=2)+"\n")
    for label,usr in usrs.items():
        case=out/label;case.mkdir()
        for name in ("set.re2","set.ma2"):
            shutil.copy2(n13/name,case/name)
        for name in ("STAGE12","makenek"):
            shutil.copy2(g/name,case/name)
        # Copy the original source (excluding historical backup/build trees);
        # both cases get their own immutable source copy and private build.
        shutil.copytree(core,case/"ACTIVE_CORE_BK/core",
                        ignore=shutil.ignore_patterns("backup*",".git","*.o","*.mod",
                                                     "__pycache__"))
        # Add only diagnostic calls to the copied core; never edit N13.
        ip=case/"ACTIVE_CORE_BK/core/induct.f"
        require(sha(ip)==core_info["original_induct_sha256"],
                "Copied induct.f differs from original")
        ip.write_text(instrument_core_text(ip.read_text()))
        require(sha(ip)==core_info["instrumented_induct_sha256"],
                "Instrumented induct.f hash mismatch")
        # Ensure no core file differs from the actual passed 1000-step run.
        prior_core={k:v for k,v in read_manifest(prior_root/label/"QH_INPUT_SHA256.txt").items()
                    if k.startswith("ACTIVE_CORE_BK/core/")}
        current_core={p.relative_to(case).as_posix():sha(p)
                      for p in (case/"ACTIVE_CORE_BK/core").rglob("*") if p.is_file()}
        require(current_core==prior_core,"copied core differs from passed 1000-step case")
        (case/"set.usr").write_text(usr)
        (case/"set.par").write_text(par)
        (case/"SIZE").write_text(size)
        (case/"set.slurm").write_text(slurm_text(args.steps))
        (case/"QH_CORE_PROVENANCE.json").write_text(json.dumps(core_info,indent=2)+"\n")
        np.savetxt(case/"QH_N13_REFERENCE.dat",ref,fmt="%.17e")
        r=read_table(g/f"qg_expected_{label}.dat",5)
        require(r.shape==(48,5),"8G quadrature rule size mismatch")
        np.savetxt(case/"QH_RULE.dat",r[:,:2],fmt="%.17e")
        (case/"QH_READY").write_text(f"{label} cold-start; {args.steps} steps; 16 MPI\n")
        subprocess.run(["bash","-n",str(case/"set.slurm")],check=True)
        write_manifest(case,case/"QH_INPUT_SHA256.txt")
    # Verify identical copied core contents across both cases.
    m0=read_manifest(out/"Q48/QH_INPUT_SHA256.txt")
    m1=read_manifest(out/"QE8/QH_INPUT_SHA256.txt")
    require({k:v for k,v in m0.items() if k.startswith("ACTIVE_CORE_BK/")}==
            {k:v for k,v in m1.items() if k.startswith("ACTIVE_CORE_BK/")},
            "copied cores differ")
    for k in ("set.re2","set.ma2","STAGE12","makenek","set.par","SIZE","set.slurm","QH_N13_REFERENCE.dat"):
        require(m0[k]==m1[k],f"paired shared input differs: {k}")
    (out/"QH_PAIR_READY").write_text(sha(out/"QH_PAIR.json")+"\n")
    print("READY",out)
    print("Original core:",core)
    print("Core files differing from Stage8G:",core_info["different_from_8G_core"])
    print("Submit Q48 and QE8 independently. No restart files copied.")

def read_surface(p,n,expected_phases):
    data={}
    for l in p.read_text().splitlines():
        if not l.strip() or l.startswith("#"): continue
        cols=l.split()
        require(len(cols)==13,"unexpected es_surface_history format")
        phase=cols[0];v=np.array([float(x.replace("D","E")) for x in cols[1:]])
        require(np.isfinite(v).all(),"nonfinite es_surface_history")
        data.setdefault(phase,[]).append(v)
    required={"FINAL",*expected_phases}
    require(required.issubset(data),"missing surface/PCORR phases: "+repr(required-set(data)))
    result={}
    for phase,rows in data.items():
        d=np.asarray(rows)
        require(np.all(d[:,0]==np.round(d[:,0])) and
                np.all((d[:,0]>=0)&(d[:,0]<=n)),"surface step outside run")
        require(np.max(abs(d[:,1]-DT*d[:,0]))<=1e-9,"wrong surface time")
        active=d[d[:,0]>0]
        require(set(active[:,0])==set(range(1,n+1)),
                "incomplete surface phase coverage: "+phase)
        if phase=="FINAL":require(len(active)==n,"duplicate FINAL diagnostics")
        result[phase]={"rows":len(d),"normal_rms_max":float(np.max(active[:,2])),
                       "tangent_rms_max":float(np.max(active[:,3])),
                       "abs_flux_proxy_max":float(np.max(abs(active[:,6]))),
                       "cut_node_target_difference_max":float(np.max(active[:,9])),
                       "final_row":active[-1].tolist()}
    return result

def native_surface(case,n):
    report={}
    for step in sorted({1,n}):
        paths=sorted(case.glob(f"es_native_r*_t{step:06d}.dat"))
        require(len(paths)==RANKS,f"expected {RANKS} rank wall files for step {step}, got {len(paths)}")
        rows=[]
        for p in paths:
            numeric=[l for l in p.read_text().splitlines()
                     if l.strip() and not l.lstrip().startswith("#")]
            if numeric: rows.append(np.loadtxt(numeric,ndmin=2))
        require(bool(rows),"no native surface samples")
        d=np.vstack(rows)
        require(d.shape==(131,19) and np.isfinite(d).all(),"bad native wall sample shape")
        d=d[d[:,1].argsort()]
        require(np.array_equal(d[:,1],np.arange(1,132)) and np.all(d[:,0]==step),
                "incomplete native wall IDs or wrong step")
        w=d[:,3]
        require(np.all(w>=0) and abs(sum(w)-2)<1e-10,"bad GL surface weights")
        gauge=d[:,8]-d[:,9];gauge-=np.average(gauge,weights=w)
        max_l=float(np.max(abs(d[:,6:8])))
        require(max_l<=1e-10,"analytical Lamb wall velocity is not zero")
        report[str(step)]={"samples":131,"raw_SEM_normal_rms":rms(w,d[:,4]),
                           "raw_SEM_tangent_rms":rms(w,d[:,5]),
                           "lamb_wall_max_abs":max_l,
                           "SEM_minus_Lamb_pressure_gf_rms":rms(w,gauge),
                           "SEM_wall_shear_rms":rms(w,d[:,10]),
                           "SEM_strong_div_rms":rms(w,d[:,12])}
    return report

def sample_check(case,label,n,raw,commit):
    sf="ne_samples.dat" if label=="Q48" else "ne_samples_qe8.dat"
    d=read_table(case/sf,11)
    rule=read_table(case/"QH_RULE.dat",2)
    required=sorted(set(range(0,min(10,n)+1))|{n}|set(range(100,n+1,100)))
    require(set(d[:,0])==set(required),"missing/unexpected extraction sample steps")
    records=[]
    for k in required:
        z=d[d[:,0]==k]
        require(z.shape==(48,11),"wrong sample count")
        z=z[z[:,1].argsort()]
        require(np.array_equal(z[:,1],np.arange(1,49)),"wrong sample IDs")
        require(np.max(abs(z[:,2]-k*DT))<1e-10,"wrong sample time")
        err_nodes=float(np.max(abs(z[:,3:5]-rule)))
        c=coeff(z[:,3],z[:,4],z[:,8:11])
        err=rel(c,raw[k])
        require(err_nodes<=1e-13 and err<=REPLAY_TOL,
                f"native coefficient replay failed at {k}: {err}")
        pred=field(z[:,3],commit[k],Q)
        records.append({"step":k,"rule_max_abs":err_nodes,"raw_replay_relative":err,
                        # The fit is evaluated at each rule's own nodes;
                        # not directly comparable across Q48/QE8.
                        "own_rule_committed_fit":metrics(z[:,3],z[:,4],z[:,8:11],pred)})
    return records

def one_case(case,label,n,phase_tags):
    check_manifest(case)
    marker=read_table(case/"QH_COMPLETE",2)
    require(marker.shape==(1,2) and np.array_equal(marker[0],[n,RANKS]),
            "job did not complete expected steps")
    log=(case/"qh_runtime.log").read_text(errors="replace")
    require("run successful: dying" in log.lower(),"abnormal Nek termination")
    require(re.search(r"Number of MPI ranks[ \t]*:[ \t]*16\b",log),
            "actual 16-rank runtime not confirmed")
    require(re.search(r"Mesh check complete for\s+6400 elements",log,re.I),
            "6400-element runtime mesh not confirmed")
    require(not re.search(r"\bNaN\b|[+-]Infinity\b",log,re.I),"nonfinite values in runtime log")
    if label=="QE8": require("QG RULE QE8" in log,"QE8 runtime rule marker absent")
    d=read_table(case/"ne_coeff_history.dat",8)
    raw,commit,recurrence=history(d,n)
    refraw,refcommit,_=history(read_table(case/"QH_N13_REFERENCE.dat",8),n)
    # A complete physical-validation run must preserve the four expected
    # field checkpoints; file contents are independently audited later.
    checkpoint_files=[case/f"set0.f{k:05d}" for k in range(1,5)]
    require(all(p.is_file() and p.stat().st_size>0 for p in checkpoint_files),
            "missing full-run field checkpoint(s)")
    checkpoint_info=[{"name":p.name,"bytes":p.stat().st_size,
                      "expected_step":10000*(i+1)}
                     for i,p in enumerate(checkpoint_files)]
    sample=sample_check(case,label,n,raw,commit)
    surface=read_surface(case/"es_surface_history.dat",n,phase_tags)
    native=native_surface(case,n)
    conv=read_table(case/"stage37_convergence_history.dat",13)
    require(conv.shape==(n,13) and np.array_equal(conv[:,0],np.arange(1,n+1)),
            "missing per-step stage37 convergence diagnostics")
    require(np.max(abs(conv[:,1]-DT*conv[:,0]))<=1e-10 and
            np.max(abs(conv[:,2]-DT))<=1e-12,"incorrect time stepping")
    require(np.max(abs(conv[:,8]-commit[1:,0,0]))<1e-8
            and np.max(abs(conv[:,9]-commit[1:,0,1]))<1e-8,
            "active coefficient phase mismatch in stage37")
    dyn=read_table(case/"stage24_dynamic_diag.dat",10)
    dyn_steps=sorted(set(range(1,min(n,10)+1))|set(range(100,n+1,100)))
    require(dyn.shape==(len(dyn_steps),10) and np.array_equal(dyn[:,0],dyn_steps),
            "dynamic cage target history missing/duplicated")
    require(np.max(abs(dyn[:,1]-DT*dyn[:,0]))<=1e-8
            and np.all(dyn[:,2:4]==1),"dynamic velocity/pressure targets not enabled")
    require(np.max(abs(dyn[:,4]))>1e-14 and np.max(abs(dyn[:,5]))>1e-14,
            "dynamic target changes not observed")
    cfl=float(np.max(conv[:,10]))
    diag={"max_CFL":cfl,"max_cage_U_res":float(np.max(abs(conv[:,5]))),
          "max_cage_P_res":float(np.max(abs(conv[:,6]))),
          "max_native_exterior_div_diagnostic":float(np.max(abs(conv[:,7]))),
          "final_cage_U_res":float(conv[-1,5]),"final_cage_P_res":float(conv[-1,6]),
          "final_native_exterior_div_diagnostic":float(conv[-1,7]),
          "max_raw_coefficient_norm":float(np.max(np.linalg.norm(raw,axis=(1,2)))),
          "max_committed_coefficient_norm":float(np.max(np.linalg.norm(commit,axis=(1,2))))}
    def maxdiff(x,y):
        return float(np.max(np.linalg.norm(x-y,axis=(1,2))/
                            np.maximum(np.linalg.norm(y,axis=(1,2)),1.)))
    old={"max_step_raw_scaled_difference":maxdiff(raw,refraw),
         "max_step_committed_scaled_difference":maxdiff(commit,refcommit)}
    milestone={}
    for k in sorted({0,1,n}|{k for k in (10,100,1000,5000,10000,15000,20000,30000,40000) if k<=n}):
        milestone[str(k)]={"time":k*DT,"committed":commit[k].tolist(),
                           "force":wall(commit[k])[2],
                           "raw_to_committed_relative":rel(raw[k],commit[k])}
    unit=np.zeros((3,2));unit[0,0]=1;cp=wall(unit)[2]
    unit[:]=0;unit[0,1]=1;cf=wall(unit)[2]
    tail_stats={}
    for key in ("Cd_pressure","Cd_viscous","Cd"):
        vals=commit[:,0,0]*cp[key]+commit[:,0,1]*cf[key]
        tail_stats[key]={str(m):{"min":float(vals[-m:].min()),
                                  "max":float(vals[-m:].max()),
                                  "mean":float(vals[-m:].mean()),
                                  "range":float(np.ptp(vals[-m:]))}
                         for m in (1000,10000)}
    out={"completed":True,"recurrence_max_scaled_error":recurrence,
         "force_tail_statistics":tail_stats,
         "field_checkpoints":checkpoint_info,
         "cage_feedback":{"sampled_steps":dyn_steps,"both_dynamic_flags":True,
                          "max_velocity_target_change":float(np.max(abs(dyn[:,4]))),
                          "max_pressure_target_change":float(np.max(abs(dyn[:,5])))},
         "sample_replay":sample,"surface_phase_metrics":surface,
         "native_wall_checkpoints":native,"diagnostics":diag,
         "vs_original_N13_16rank":old,"milestones":milestone,
         "CFL_guard_pass":bool(cfl<=CFL_MAX)}
    return out,raw,commit,conv

def analyze(args):
    root=args.out.resolve();meta=json.loads((root/"QH_PAIR.json").read_text())
    n=meta["steps"]
    require(n==FULL_STEPS and meta.get("ranks")==RANKS,"not the full 16-MPI pair")
    phases=meta["core"]["required_surface_phases"]
    cases={};arrays={}
    for label in ("Q48","QE8"):
        try:
            r,*a=one_case(root/label,label,n,phases)
            cases[label]=r;arrays[label]=a
        except Exception as ex:
            cases[label]={"completed":False,"error":f"{type(ex).__name__}: {ex}"}
    report={"steps":n,"dt":DT,"scope":meta["scope"],"cases":cases,
            "criteria":{"coefficient_replay":REPLAY_TOL,
                        "N13_control_max_scaled_difference":CONTROL_TOL,
                        "CFL_max":CFL_MAX,"relative_envelope_guard_factor":REG_FACTOR,
                        "envelope_absolute_floor":REG_FLOOR},
            "full_run_pass":False,"ready_for_production":False,
            "physical_improvement_proven":False}
    if len(arrays)==2:
        q48=cases["Q48"];qe8=cases["QE8"]
        ctl=q48["vs_original_N13_16rank"]
        control=all(v<=CONTROL_TOL for v in ctl.values())
        keys=("max_cage_U_res","max_cage_P_res","max_native_exterior_div_diagnostic",
              "max_raw_coefficient_norm","max_committed_coefficient_norm")
        regress={}
        for k in keys:
            v0=q48["diagnostics"][k];v1=qe8["diagnostics"][k]
            lim=REG_FACTOR*v0+REG_FLOOR
            regress[k]={"Q48":v0,"QE8":v1,"limit":lim,"pass":bool(v1<=lim)}
        # FINAL raw SEM wall metrics are reported, not forced to zero.
        a,b=arrays["Q48"],arrays["QE8"]
        # Guard the last 20 percent separately: an initial pressure transient
        # must not mask late growth of cage residuals or coefficients.
        tail=max(1,int(math.ceil(.2*n)))
        for key,col in (("tail_cage_U",5),("tail_cage_P",6),("tail_div",7)):
            v0=float(np.max(abs(a[2][-tail:,col])))
            v1=float(np.max(abs(b[2][-tail:,col])))
            lim=REG_FACTOR*v0+REG_FLOOR
            regress[key]={"Q48":v0,"QE8":v1,"limit":lim,"pass":bool(v1<=lim)}
        for key,idx in (("tail_raw_norm",0),("tail_commit_norm",1)):
            v0=float(np.max(np.linalg.norm(a[idx][-tail:],axis=(1,2))))
            v1=float(np.max(np.linalg.norm(b[idx][-tail:],axis=(1,2))))
            lim=REG_FACTOR*v0+REG_FLOOR
            regress[key]={"Q48":v0,"QE8":v1,"limit":lim,"pass":bool(v1<=lim)}
        report["Q48_control_pass"]=bool(control)
        report["candidate_regression_guards"]=regress
        report["final_coefficient_difference_relative"]=rel(b[1][-1],a[1][-1])
        report["full_run_pass"]=bool(control and q48["CFL_guard_pass"] and
                                     qe8["CFL_guard_pass"] and
                                     all(x["pass"] for x in regress.values()))
        with (root/"qh_history.csv").open("w",newline="") as f:
            w=csv.writer(f);w.writerow(["rule","step","time","Cd_pressure","Cd_viscous","Cd",
                                        "raw_norm","commit_norm","cage_U","cage_P","div_diagnostic","CFL"])
            # Cd is linear in n=1 coefficients. Compute unit response once;
            # do not repeatedly perform quadrature for every timestep.
            u=np.zeros((3,2));u[0,0]=1;cp=wall(u)[2]
            u[:]=0;u[0,1]=1;cf=wall(u)[2]
            for label,(raw,c,cv) in arrays.items():
                for k in range(n+1):
                    p,f1=c[k,0]
                    d=[p*cp[z]+f1*cf[z] for z in ("Cd_pressure","Cd_viscous","Cd")]
                    row=[] if k==0 else cv[k-1,[5,6,7,10]].tolist()
                    w.writerow([label,k,k*DT,*d,np.linalg.norm(raw[k]),np.linalg.norm(c[k]),
                                *(row if row else ["","","",""])])
    (root/"qh_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k!="cases"},indent=2))
    for label,d in cases.items():
        print(label, "completed" if d["completed"] else d["error"])
    return 0 if report["full_run_pass"] else 2

def collect(args):
    import tarfile
    root=args.out.resolve()
    dest=args.archive.resolve() if args.archive else root.parent/(root.name+"_RESULTS.tar.gz")
    require(not dest.exists(),"result archive exists; choose --archive with a fresh name")
    require(dest!=root and root not in dest.parents,"archive must be outside case tree")
    top_files=[root/"QH_PAIR.json",root/"QH_PAIR_READY",root/"qh_audit.json",root/"qh_history.csv"]
    include_names={"SIZE","STAGE12","set.usr","set.par","set.slurm","QH_READY","QH_COMPLETE",
                   "set.re2","set.ma2","makenek"}
    with tarfile.open(dest,"w:gz") as tar:
        tar.add(Path(__file__).resolve(),arcname=Path(__file__).name)
        for p in top_files:
            if p.is_file():tar.add(p,arcname=f"{root.name}/{p.name}")
        for label in ("Q48","QE8"):
            case=root/label
            if not case.is_dir():continue
            for p in sorted(case.iterdir()):
                if not p.is_file():continue
                if (p.name in include_names or p.name.startswith(("QH_","slurm_","qh_"))
                    or p.suffix in (".dat",".csv",".json",".log")
                    or (args.include_fields and re.fullmatch(r"set0\.f\d{5}",p.name))):
                    tar.add(p,arcname=f"{root.name}/{label}/{p.name}")
            if label=="Q48" and (case/"ACTIVE_CORE_BK/core").is_dir():
                tar.add(case/"ACTIVE_CORE_BK/core",
                        arcname=f"{root.name}/{label}/ACTIVE_CORE_BK/core")
    print(dest)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("prepare","analyze","collect","selftest"))
    p.add_argument("--n13",type=Path,default=Path("NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P"))
    p.add_argument("--stage8g",type=Path,default=Path("NATIVE_QUADRATURE_8G"))
    p.add_argument("--core",type=Path,help="actual original N13 core directory, not the global current core")
    p.add_argument("--steps",type=int,choices=(40000,),default=40000)
    p.add_argument("--prior",type=Path,help="passed 1000-step V3 paired directory")
    p.add_argument("--out",type=Path,default=Path("ORIGINAL_PHYSALIS_8I_FULL_16"))
    p.add_argument("--archive",type=Path)
    p.add_argument("--include-fields",action="store_true")
    a=p.parse_args()
    if a.action=="prepare":prepare(a)
    elif a.action=="analyze":return analyze(a)
    elif a.action=="collect":collect(a)
    else:
        print(json.dumps(selftest(),indent=2))
        subprocess.run(["bash","-n"],input=slurm_text(FULL_STEPS),text=True,check=True)
        print("Slurm shell syntax PASS")
    return 0

if __name__=="__main__":
    raise SystemExit(main())
