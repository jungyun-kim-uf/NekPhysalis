#!/usr/bin/env python3
"""Prepare actual NekPhysalis full runs; analyze native runtime surface samples.
Python is preparation/postprocessing only. No CFD solver in Python."""
import argparse, csv, hashlib, json, math, re, shutil, subprocess, tarfile
from pathlib import Path
CASES={"B00_S1":1008,"B01_C2":1064,"B02_C3":1078}
RAD=[1.,1.0001,1.0002,1.001,1.002,1.01,1.05]
def replace1(s,a,b):
    if s.count(a)!=1: raise ValueError("expected exactly one source anchor: "+a)
    return s.replace(a,b,1)
def patch_usr(s,mode):
    s=replace1(s,"stage9_cage_mode = 1008",f"stage9_cage_mode = {mode}")
    start=s.index("      subroutine stage38_sample_near_sphere\n")
    end=s.index("\n      end\n",start)+len("\n      end\n")
    r=s[start:end].replace("stage38_sample_near_sphere","stage40_sample_surface").replace("stage38_rings_r","stage40_surface_r")
    for i,v in enumerate(RAD,1):
        r,n=re.subn(r"(?m)^      ra\("+str(i)+r"\)=.*$",f"      ra({i})={v:.7f}d0",r)
        assert n==1
    # Exact radius passed to Lamb evaluation at the physical surface; no hard zero.
    r=replace1(r,"         rr=sqrt(ddz*ddz+ddr*ddr)","         rr=phys_a*rrhat(i)")
    s=replace1(s,"     $   call stage38_sample_near_sphere","     $   call stage38_sample_near_sphere\n      if (istep.gt.0 .and.\n     $   (mod(istep,10000).eq.0 .or. lastep.eq.1))\n     $   call stage40_sample_surface")
    return s+"\n"+r
def patch_nav(s,mode):
    return replace1(s,"         if (stage9_cage_mode.ne.1008) return",f"         if (stage9_cage_mode.ne.{mode}) return")
def patch_ind(s):
    i=s.lower().index("subroutine s1_divaudit")
    return s[:i]+replace1(s[i:],"      if (istep.gt.100) return","c     Stage40: retain divergence diagnostics at every step.")
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def prepare(src,out):
    src=src.resolve(); out=out.resolve()
    if any(c.isspace() for c in str(out)): raise ValueError("Nek build path contains whitespace")
    if out.exists(): raise FileExistsError(out)
    required=["set.usr","set.par","SIZE","set.slurm","makenek","prepare_mesh.sh","postprocess_Q6_diag.py","README_Q6_Diagnostic.md","ACTIVE_CORE_BK/core/navier1.f","ACTIVE_CORE_BK/core/induct.f"]
    for f in required:
        if not (src/f).is_file(): raise FileNotFoundError(src/f)
    par=(src/"set.par").read_text()
    for key,val in [("numSteps",40000),("writeInterval",10000)]:
        if not re.search(r"(?im)^\s*"+key+r"\s*=\s*"+str(val)+r"\s*$",par): raise ValueError(key)
    if re.search(r"(?im)^\s*startFrom\s*=\s*\S+",par): raise ValueError("active restart")
    if not re.search(r"(?m)^#SBATCH --ntasks=16\s*$",(src/"set.slurm").read_text()): raise ValueError("expected existing 16 MPI launcher")
    usr=(src/"set.usr").read_text()
    nav=(src/"ACTIVE_CORE_BK/core/navier1.f").read_text()
    ind=(src/"ACTIVE_CORE_BK/core/induct.f").read_text()
    patches={k:(patch_usr(usr,m),patch_nav(nav,m),patch_ind(ind)) for k,m in CASES.items()}
    out.mkdir(parents=True)
    for k,m in CASES.items():
        d=out/k; d.mkdir()
        for f in src.iterdir():
            if f.is_file() and (f.name in {"SIZE","STAGE12","makenek","makefile"} or f.suffix in {".sh",".py",".box",".re2",".ma2",".map",".rea",".usr",".par",".slurm",".h",".inc",".md"}):
                shutil.copy2(f,d/f.name)
        shutil.copytree(src/"ACTIVE_CORE_BK/core",d/"ACTIVE_CORE_BK/core",symlinks=False)
        for f,s in zip(["set.usr","ACTIVE_CORE_BK/core/navier1.f","ACTIVE_CORE_BK/core/induct.f"],patches[k]):
            (d/f).write_text(s)
        # Existing launcher is retained, with an extra required surface output check.
        sl=(d/"set.slurm").read_text()
        sl=replace1(sl,'test -f drag.dat || fail "missing drag.dat"','test -f stage40_surface_r00000_t040000.dat || fail "missing exact surface output"\ntest -f drag.dat || fail "missing drag.dat"')
        (d/"set.slurm").write_text(sl)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        meta={"case":k,"mode":m,"MPI_ranks":16,"numSteps":40000,"surface_radii":RAD,"source":str(src),"sha256":{f:sha(d/f) for f in required}}
        (d/"STAGE40_META.json").write_text(json.dumps(meta,indent=2))
        print("READY",d)
    (out/"submit_all.sh").write_text("""#!/bin/bash
set -eu
cd "$(dirname "$0")"
for c in B00_S1 B01_C2 B02_C3; do
  (cd "$c"; sbatch set.slurm)
done
""")
def analyze(root):
    # Surface area average = (1/2) integral over cos(theta).
    rows=[]; metrics=[]
    for case in CASES:
        d=root/case
        files=sorted(d.glob("stage40_surface_r*_t*.dat"))
        if not files: print("MISSING",case); continue
        points={}
        for f in files:
            for line in f.read_text().splitlines():
                if not line.strip() or line.startswith("#"): continue
                a=line.split()
                if len(a)!=20: raise ValueError(f"{f}: invalid column count {len(a)}")
                rid,j,step=map(int,a[:3]); time,s,ct,w,z,r,uz,ur,p,luz,lur,lp,gzz,gzr,grz,grr=map(float,[x.replace("D","E") for x in a[3:-1]])
                if int(a[-1])>=2 or not all(map(math.isfinite,[time,s,ct,w,z,r,uz,ur,p,luz,lur,lp,gzz,gzr,grz,grr])): raise ValueError(f)
                st=math.sqrt(max(0,1-ct*ct))
                un=ct*uz+st*ur; ut=-st*uz+ct*ur
                ln=ct*luz+st*lur; lt=-st*luz+ct*lur
                # physical stress, z/R coordinate convention, mu=1e-4.
                mu=1e-4
                tau=mu*(2*ct*st*(grr-gzz)+(ct*ct-st*st)*(gzr+grz))
                visc_n=2*mu*(ct*ct*gzz+st*st*grr+ct*st*(gzr+grz))
                key=(step,rid,j)
                if key in points: raise ValueError(f"duplicate {case} {key}")
                points[key]=(time,s,ct,w,un,ut,ln,lt,p,lp,tau,visc_n)
        for step in sorted({k[0] for k in points}):
            ring=[points[step,1,j] for j in range(1,49)]
            if abs(sum(x[3] for x in ring)-2)>1e-10: raise ValueError("quadrature")
            if any(abs(x[1]-1)>1e-12 for x in ring): raise ValueError("not surface")
            mean=lambda idx: sum(x[3]*x[idx] for x in ring)/2
            pg=mean(8); lg=mean(9)
            E=lambda idx: sum(x[3]*x[idx]**2 for x in ring)/2
            q={"case":case,"step":step,"time":ring[0][0]}
            for label,idx in [("penetration",4),("slip",5),("lamb_normal",6),("lamb_tangent",7)]:
                q[label+"_mean_square"]=E(idx); q[label+"_rms"]=math.sqrt(E(idx)); q[label+"_max_sampled"]=max(abs(x[idx]) for x in ring)
            q["net_flux_per_area"]=mean(4)
            q["net_flux"]=4*math.pi*.005**2*mean(4)
            for label in ["penetration","slip","lamb_normal","lamb_tangent"]:
                q[label+"_surface_L2"]=math.sqrt(4*math.pi*.005**2)*q[label+"_rms"]
            q["velocity_rms"]=math.sqrt(E(4)+E(5))
            q["velocity_surface_L2"]=math.sqrt(4*math.pi*.005**2)*q["velocity_rms"]
            q["pressure_gauge_free_mismatch_rms"]=math.sqrt(sum(x[3]*((x[8]-pg)-(x[9]-lg))**2 for x in ring)/2)
            q["sem_shear_rms"]=math.sqrt(E(10))
            shear_err=0.; shear_fd_diff=0.
            for j,x in enumerate(ring,1):
                time,s,ct,w,un,ut,ln,lt,p,lp,tau,vn=x
                a=points[step,2,j]; b=points[step,3,j]
                h=1e-4*.005
                # one-sided derivative, subtract surface value; include spherical geometric terms.
                deriv=(-3*lt+4*a[7]-b[7])/(2*h)
                # angular derivative of analytic un at surface should vanish, not independently checked.
                ltau=1e-4*(deriv-lt/.005)
                c=points[step,4,j]; d2=points[step,5,j]
                ltau2=1e-4*((-3*lt+4*c[7]-d2[7])/(2*1e-3*.005)-lt/.005)
                shear_err+=w*(tau-ltau)**2/2
                shear_fd_diff+=w*(ltau-ltau2)**2/2
                rows.append(dict(case=case,step=step,time=time,theta_deg=math.degrees(math.acos(ct)),weight=w,un=un,ut=ut,un_squared=un*un,ut_squared=ut*ut,lamb_un=ln,lamb_ut=lt,p=p,p_lamb=lp,p_gauge_free=p-pg,p_lamb_gauge_free=lp-lg,sem_shear=tau,lamb_shear_fd=ltau,lamb_shear_fd_coarse=ltau2,shear_difference=tau-ltau,sem_normal_traction=vn-(p-pg)))
            q["shear_mismatch_rms"]=math.sqrt(shear_err)
            q["lamb_shear_fd_refinement_rms"]=math.sqrt(shear_fd_diff)
            metrics.append(q)
    for name,data in [("surface_distribution.csv",rows),("surface_metrics.csv",metrics)]:
        if data:
            with (root/name).open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
    print("surface checkpoints:",len(metrics))
def main():
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["prepare","analyze"])
    p.add_argument("--source",type=Path,default=Path("STAGE1_FULL_RUNS/A03_CONSISTENT"))
    p.add_argument("--out",type=Path,default=Path("STAGE2_SURFACE_RUNS"))
    a=p.parse_args()
    if a.action=="prepare": prepare(a.source,a.out)
    else: analyze(a.out)
if __name__=="__main__": main()
