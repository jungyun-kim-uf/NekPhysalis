#!/usr/bin/env python3
"""Create five independent global 32-rank cases from immutable verified 9R."""
from pathlib import Path
import argparse,json,shutil,subprocess
import Stage10A as a
import Stage9Z as sz
import NekPhysalis_stage9V_verify_32 as v
import NekPhysalis_stage9P_all_orders as sp
import operators_L as op
HERE=Path(__file__).resolve().parent
def prepare(previous,out,steps,order):
    if out.exists():raise FileExistsError(out)
    src,manifest,bf,com=v.verify_base(previous)
    P,blocks=op.make(order);checks=op.preflight(P,blocks)
    out.mkdir(parents=True)
    configs={}
    interval=steps//4
    paths0=[rel for _,rel in manifest]
    for mode,name in enumerate(op.MODES):
        d=out/name;d.mkdir()
        paths=paths0.copy()
        for rel in paths:
            target=d/rel;target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,target)
        if mode:
            f=d/"set.usr";f.write_text(f.read_text()+"\n"+(HERE/"sl_cut.f").read_text())
            f=d/"ACTIVE_CORE_BK/core/plan4.f"
            s=f.read_text()
            s=sz.once(s,"      call sm_lift_begin(pr)\n","      call sm_lift_begin(pr)\n      call sl_cut_defect\n")
            f.write_text(s)
            op.write(d/"SL_CUT_MATRIX.dat",blocks,mode)
            paths.append("SL_CUT_MATRIX.dat")
        f=d/"set.par";s=f.read_text()
        s=sz.once(s,"numSteps = 40000",f"numSteps = {steps}")
        s=sz.once(s,"writeInterval = 10000",f"writeInterval = {interval}")
        f.write_text(s)
        f=d/"set.slurm";s=sz.patch_slurm(f.read_text(),name,steps,32)
        s=sz.once(s,'cd "${SLURM_SUBMIT_DIR:?}"\n','')
        marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
        s=sz.once(s,marker,marker+f'\n[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case working directory"')
        if steps<=1000:s=sz.once(s,"#SBATCH --time=1-12:00:00","#SBATCH --time=02:00:00")
        if mode:
            marker=f"printf '%s\\n' '{steps} 32' > QH_COMPLETE"
            s=sz.once(s,marker,
                f'test -s SL_DEFECT_HISTORY.dat || fail "missing cut defect history"\n'
                f'[[ "$(wc -l < SL_DEFECT_HISTORY.dat)" == "{steps-100}" ]] || fail "cut defect history coverage"\n'+marker)
        f.write_text(s)
        conf=json.loads((d/"sf_config.json").read_text())
        conf.update(steps=steps,ranks=32,ccmt=False,write_interval=interval,final_time=steps*2e-5,
            milestones=[k for k in conf["milestones"] if k<=steps],walltime="02:00:00" if steps<=1000 else "1-12:00:00",
            stage10l=name,cut_quadrature=order,defect_activation_after=100,status="experimental_MPI_unvalidated",
            pressure_rhs="native PLAN4 with same corrected bfx/bfy as momentum" if mode else "9R unmodified")
        a.dump(d/"sf_config.json",conf);configs[name]=conf
        (d/"QH_READY").write_text(f"Stage10L {name}, immutable 9R inputs\n")
        sp.write_manifest(d,paths)
        a.req(len(sp.verify(d))==len(paths),"manifest")
        a.req("--ntasks=32\n" in s and "--ntasks-per-node=32\n" in s and "--cpus-per-task=1\n" in s
              and not any(k in s for k in ("#SBATCH --account","#SBATCH --qos","#SBATCH --partition","#SBATCH --array")),"resource policy")
        subprocess.run(["bash","-n",str(f)],check=True)
        changed={rel for h,rel in manifest if a.sha(d/rel)!=h}
        permitted={"set.usr","ACTIVE_CORE_BK/core/plan4.f","set.par","set.slurm","sf_config.json","QH_READY"}
        a.req(changed<=permitted,"unexpected input changes")
        print(name,"PREP PASS",len(paths),"inputs",flush=True)
    a.dump(out/"QH_PAIR.json",configs)
    (out/"QH_PAIR_READY").write_text(a.sha(out/"QH_PAIR.json")+"\n")
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    a.dump(out/"SL_preflight.json",{"quadrature":order,"tests":checks,"CFD_steps":0,"mode":"input generation only"})
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--previous",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--steps",type=int,choices=(1000,40000),default=1000);p.add_argument("--order",type=int,choices=(48,64),default=48)
    x=p.parse_args();prepare(x.previous,x.out,x.steps,x.order)
