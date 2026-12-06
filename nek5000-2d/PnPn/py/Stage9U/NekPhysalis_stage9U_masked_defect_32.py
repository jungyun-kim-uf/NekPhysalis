#!/usr/bin/env python3
"""Stage9U: masked, momentum-consistent defect correction from exact 9R.
Four experimental variants, no new trace condition or momentum-source mask.
Requires bundled modules and su9u_correct.f.in. Full MPI runtime unvalidated.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(k,"1")
import argparse, json, re, shutil, subprocess, traceback
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9R_combined_32 as sr

NAMES={"P8_U_GLOBAL_1":(0,1),"P8_U_GLOBAL_2":(0,2),
       "P8_U_CUT_1":(1,1),"P8_U_CUT_2":(1,2)}
BASE="P8_HARMONIC_HN5_DIV_TARGET"
BASE_MANIFEST="e71a9b6017ee63c7661e4d9bc1aff822b48af03c757aebe168f6adcddc10a86d"
FIELDS={20000:"a97a07c3d1d4edfec206658e455f558d9b3c77244b044b4b200353b21c50d387",
        40000:"7ee46adeaa3055c0e9fa103416cd04604f0794b1cd3976039b817ffadc99bd2a"}
BF_HASH="f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350"
DT=2e-5
STEPS=40000
SMOKE=1000
HERE=Path(__file__).resolve().parent
req=sp.req

def patch_core(text):
    # Only the PLAN4 driver changes; CRESPSP and CRESVSP stay byte-identical.
    a="         call sm_post_pressure\n"
    b="         call sm_velocity_check\n"
    req(text.count(a)==text.count(b)==1,"PLAN4 hook mismatch")
    text=text.replace(a,"")
    return text.replace(b,"         call su9u_correct\n         call sm_post_pressure\n"+b)

def prepare(args):
    prev=args.previous.resolve();root=args.out.resolve();src=prev/BASE
    req(not root.exists(),"output exists; never overwrite a previous run")
    req(sp.sha(src/"QH_INPUT_SHA256.txt")==BASE_MANIFEST,"not exact archived 32-rank 9R manifest")
    rows=sp.verify(src);req(len(rows)==166,"9R input count")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 32","9R not completed at 32 ranks")
    for k,h in FIELDS.items():req(sp.sha(src/f"set0.f{k//10000:05d}")==h,"9R binary identity")
    bf=args.bf_npz if args.bf_npz is not None else prev/"bf_reference_t0p4.npz"
    req(bf.is_file(),"BF path must be an actual NPZ file")
    req(sp.sha(bf)==BF_HASH,"BF not exact archived 9R reference")
    sr.validate_bf(bf)
    usr=(src/"set.usr").read_text()
    corepath="ACTIVE_CORE_BK/core/plan4.f"
    core=(src/corepath).read_text()
    patched=patch_core(core)
    req("su9u_correct" not in usr and "st9t_source" not in usr,"source already patched")
    req("subroutine so_prepare_graddiv" not in usr,"unexpected 9O correction")
    helper=(HERE/"su9u_correct.f.in").read_text()
    req(helper.count("LOCAL_MODE")==1 and helper.count("N_PASSES")==1,"invalid helper template")
    sp.ACTIVE_HN=5
    _,_,com,last,rec=sp.coefficient_history(src)
    req(last==STEPS and rec<1e-10,"9R history invalid")
    grid=sp.common_grid();mu,w=sp.gauss_wall()
    refs={}
    for k in FIELDS:
        f=sp.Field(src/f"set0.f{k//10000:05d}")
        req(f.step==k and f.n==9 and f.affine and f.word==8 and abs(f.time-k*DT)<1e-8,"9R binary format")
        refs[k]=(f.affine_sample(grid[:,:2]),f.wall(mu),f.time,com[k])
    chosen=list(dict.fromkeys(args.cases))
    req(chosen and set(chosen)<=set(NAMES),"invalid cases")
    steps=SMOKE if args.smoke else STEPS
    interval=steps//4
    root.mkdir(parents=True)
    shutil.copy2(bf,root/"bf_reference_t0p4.npz")
    for k,(data,wall,time,coeff) in refs.items():
        np.savez(root/f"reference_9R_t{k:06d}.npz",grid=grid,data=data,wall=wall,mu=mu,w=w,time=time,coeff=coeff)
    refnames=["bf_reference_t0p4.npz"]+[f"reference_9R_t{k:06d}.npz" for k in FIELDS]
    (root/"SU_REFERENCE_SHA256.txt").write_text("".join(sp.sha(root/n)+"  "+n+"\n" for n in refnames))
    cfg={}
    for name in chosen:
        local,passes=NAMES[name]
        d=root/name;d.mkdir()
        for _,rel in rows:
            dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst)
        (d/corepath).write_text(patched)
        u=usr.rstrip()+"\n"+helper.replace("LOCAL_MODE",str(local)).replace("N_PASSES",str(passes))
        (d/"set.usr").write_text(u)
        par=(d/"set.par").read_text()
        par=sp.once(par,"numSteps = 40000",f"numSteps = {steps}")
        par=sp.once(par,"writeInterval = 10000",f"writeInterval = {interval}")
        (d/"set.par").write_text(par)
        sl=(d/"set.slurm").read_text()
        sl=sp.once(sl,"#SBATCH --job-name=SN9R_COMBINED",f"#SBATCH --job-name=SN9U_{'C' if local else 'G'}{passes}{'_S' if args.smoke else ''}")
        sl=sp.once(sl,'echo "SN9R P8_HARMONIC_HN5_DIV_TARGET cold-start, ranks=32"',
            f'echo "SN9U {name} cold-start, ranks=32, steps={steps}"')
        sl=sp.once(sl,"test -s sm_core_history.dat || fail \"missing core check\"",
            "test -s sm_core_history.dat || fail \"missing core check\"\n"
            "test -s su9u_defect_history.dat || fail \"missing defect audit\"")
        # Three explicit step-count guards in the exact 9R SLURM.
        sl=sp.once(sl,"*40000[[:space:]]*$",f"*{steps}[[:space:]]*$")
        sl=sp.once(sl,'[[ "$last_step" == "40000" ]]',f'[[ "$last_step" == "{steps}" ]]')
        sl=sp.once(sl,"'40000 32' >",f"'{steps} 32' >")
        if args.smoke:sl=sp.once(sl,"#SBATCH --time=1-12:00:00","#SBATCH --time=02:00:00")
        (d/"set.slurm").write_text(sl)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        c=json.loads((d/"sf_config.json").read_text())
        c.update(stage9u_variant=name,stage9u_local=local,stage9u_passes=passes,
                 source_case="9R",status="experimental_masked_defect_correction",
                 pressure_rhs="unmodified 9R predictor; coupled correction after velocity solve",
                 steps=steps,write_interval=interval,final_time=steps*DT,
                 smoke=args.smoke,walltime="02:00:00" if args.smoke else c["walltime"],
                 milestones=[m for m in c["milestones"] if m<=steps])
        sp.dump(d/"sf_config.json",c)
        prov=json.loads((d/"QH_CORE_PROVENANCE.json").read_text())
        prov.update(stage9u_parent_plan4_sha256=sp.sha(src/corepath),
                    stage9u_plan4_sha256=sp.sha(d/corepath),
                    stage9u_change="9R predictor unchanged, coupled correction before cage checks")
        sp.dump(d/"QH_CORE_PROVENANCE.json",prov)
        (d/"QH_READY").write_text(f"Stage9U {name}; 32 ranks; {steps} steps\n")
        sp.write_manifest(d,[rel for _,rel in rows])
        cfg[name]=c
    sp.dump(root/"QH_PAIR.json",cfg)
    (root/"QH_PAIR_READY").write_text(sp.sha(root/"QH_PAIR.json")+"\n")
    check(root)

def check(root):
    root=Path(root)
    req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"configuration checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(cfg and set(cfg)<=set(NAMES),"invalid case set")
    req(len({c["steps"] for c in cfg.values()})==1,"mixed smoke/full root")
    for h,n in sp.readmanifest(root/"SU_REFERENCE_SHA256.txt"):
        req(sp.sha(root/n)==h,"reference checksum")
    for name,c in cfg.items():
        local,passes=NAMES[name];d=root/name
        req(c["ranks"]==32 and c["steps"] in (SMOKE,STEPS) and c["dt"]==DT and c["order"]==8 and
            c["pressure_order"]==8 and c["active_hn"]==5 and not c["ccmt"] and
            c["stage9u_local"]==local and c["stage9u_passes"]==passes and
            c["smoke"]==(c["steps"]==SMOKE),"case configuration")
        req(len(sp.verify(d))==166,"manifest length")
        req(json.loads((d/"sf_config.json").read_text())==c,"case config mismatch")
        req(f"parameter(sulocal={local},supasses={passes})" in (d/"set.usr").read_text(),"mode mismatch")
        par=(d/"set.par").read_text()
        req(re.search(rf"^numSteps\s*=\s*{c['steps']}\s*$",par,re.M) and
            re.search(rf"^writeInterval\s*=\s*{c['write_interval']}\s*$",par,re.M),"par step guard")
        sl=(d/"set.slurm").read_text()
        req("#SBATCH --ntasks=32\n" in sl and "#SBATCH --ntasks-per-node=32\n" in sl,"SLURM rank guard")
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        print(name,"CHECKSUM PASS")
    return cfg

COLS=["time","global_before","global_after","cut_before","cut_after","alpha",
      "pressure_direction_residual","pressure_direction_rhs_norm",
      "axial_response_residual","radial_response_residual",
      "max_constrained_increment","trial_dp_max","trial_du_max",
      "momentum_before","momentum_after","momentum_response_bound"]

def defect_audit(d,local,passes,steps,complete):
    x=np.loadtxt(d/"su9u_defect_history.dat",ndmin=2)
    req(x.shape[1]==21 and np.isfinite(x).all(),"invalid defect diagnostic")
    req(np.all(x[:,1]==local) and np.all(x[:,3]==2),"mode or cut-element count")
    req(np.all(np.diff(x[:,0])>=0) and np.all(np.diff(x[:,4])>=0),"history ordering")
    req(np.all(x[:,4]>=0) and np.all(x[:,4]<=x[:,0]*passes),"accepted count")
    req(np.allclose(x[:,5],x[:,0]*DT,atol=1e-8,rtol=0),"history time")
    req(np.all((x[:,10]>=0)&(x[:,10]<=1)) and np.all(x[:,15]<=1e-9),"alpha or constraints")
    req(np.all(x[:,7]<=x[:,6]+np.maximum(1e-10,1e-9*x[:,6])),"global non-descent")
    if local:
        req(np.all(x[:,9]<=x[:,8]+np.maximum(1e-9,1e-9*x[:,8])),"cut non-descent")
    req(np.all(x[:,19]<=x[:,18]+x[:,20]+np.maximum(1e-8,1e-6*x[:,18])),"momentum balance")
    if complete:
        expect=np.repeat(np.r_[1:4,100:steps+1:100],passes)
        req(np.array_equal(x[:,0],expect) and np.array_equal(x[:,2],np.tile(np.arange(1,passes+1),len(expect)//passes)),"incomplete pass history")
    accepted=int(x[-1,4])
    final_step=int(x[-1,0])
    return {"rows":len(x),"final_step":final_step,"accepted_corrections_through_last_audit":accepted,
            "acceptance_fraction_through_last_audit":accepted/(final_step*passes),
            "last_pass":dict(zip(COLS,x[-1,5:].tolist())),
            "max":dict(zip(COLS,np.max(x[:,5:],axis=0).tolist())),
            "sampled_global_reduction_median":float(np.median((x[:,6]-x[:,7])/np.maximum(x[:,6],1e-30))),
            "sampled_cut_reduction_median":float(np.median((x[:,8]-x[:,9])/np.maximum(x[:,8],1e-30))),
            "scope":"assembled free pressure continuity rows; mass norm; not pointwise exterior divergence"}

def analyze(args):
    root=args.out;cfg=check(root);report=root/"stage9u_analysis"
    req(not report.exists(),"analysis already exists; preserve it and use a new report name")
    report.mkdir()
    sp.ACTIVE_HN=5
    bf=root/"bf_reference_t0p4.npz"
    result={"BF_reference":sr.validate_bf(bf),"cases":{},
            "scope":"predictor pressure residual separate from corrected momentum/continuity; no convergence claim from a smoke run"}
    result["9R_BF"]=sr.compare(root/"reference_9R_t020000.npz",bf,report,"9R")
    for name,c in cfg.items():
        d=root/name;local,passes=NAMES[name];steps=c["steps"]
        complete=(d/"QH_COMPLETE").is_file() and (d/"QH_COMPLETE").read_text().strip()==f"{steps} 32"
        r={"case":name,"completion_marker":complete,"smoke":c["smoke"]}
        try:r["defect_audit"]=defect_audit(d,local,passes,steps,complete)
        except Exception as e:
            r["defect_audit_error"]=str(e);r["defect_audit_traceback"]=traceback.format_exc()
        try:
            q=sp.case_audit(d,8,DT,steps,report/name,expected_beta=None if c["smoke"] else .01,ranks=32)
            r.update(q)
            if complete and not c["smoke"]:
                req(r["solver"]["GMRES_solves_per_step"]==1+passes,"predictor/corrector GMRES count")
            if complete:
                g=r["cage_geometry"]
                req(abs(g["q_over_a"]-1.14)<1e-10 and abs(g["max_u_over_a"]-1.09852265458728)<1e-10 and g["status"]=="PASS","9R cage geometry changed")
            if c["smoke"]:r["primary_convergence_eligible"]=False
            for k in FIELDS:
                f=report/name/f"native_t{k:06d}.npz"
                if not f.is_file():continue
                with np.load(f,allow_pickle=False) as x,np.load(root/f"reference_9R_t{k:06d}.npz",allow_pickle=False) as y:
                    req(np.allclose(x["grid"],y["grid"],atol=2e-13,rtol=1e-10),"grid mismatch")
                    r["checkpoints"][str(k)]["difference_vs_9R"]=sp.region_errors(x["grid"],x["data"],y["data"])
            f=report/name/"native_t020000.npz"
            if f.is_file():r["BF_comparison"]=sr.compare(f,bf,report,name)
        except Exception as e:
            r["field_or_solver_audit_error"]=str(e);r["field_or_solver_audit_traceback"]=traceback.format_exc()
            print(name,"AUDIT ERROR",e)
        if "defect_audit_error" in r or "field_or_solver_audit_error" in r:r["primary_convergence_eligible"]=False
        result["cases"][name]=r
    sp.dump(report/"stage9u_audit.json",result)
    print(report/"stage9u_audit.json")

def main():
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest="mode",required=True)
    a=s.add_parser("prepare");a.add_argument("--previous",type=Path,required=True);a.add_argument("--out",type=Path,required=True);a.add_argument("--bf-npz",type=Path)
    a.add_argument("--smoke",action="store_true",help="1000 steps, separate root, no BF convergence claim")
    a.add_argument("--cases",nargs="+",choices=list(NAMES),default=list(NAMES))
    for m in ("check","analyze","collect"):
        a=s.add_parser(m);a.add_argument("--out",type=Path,required=True)
        if m=="collect":a.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.mode=="prepare":prepare(a)
    elif a.mode=="check":check(a.out)
    elif a.mode=="analyze":analyze(a)
    else:
        a.extra_scripts=[Path(__file__),Path(sr.__file__),Path(sr.sq.__file__),HERE/"su9u_correct.f.in"]
        sp.collect(a)
if __name__=="__main__":main()
