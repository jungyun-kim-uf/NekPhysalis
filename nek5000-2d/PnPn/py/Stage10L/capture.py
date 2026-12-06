#!/usr/bin/env python3
"""Stage10G read-only native vector capture. No production equation change."""
import argparse,json,shutil,subprocess
from pathlib import Path
import Stage10B as tb
import Stage10A as a
import Stage9Z as sz
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
HERE=Path(__file__).resolve().parent
SAMPLES=(1,2,3,10,100,1000,2500,5000,10000,19998,19999,20000,20001,20002,30000,39998,39999,40000)
def prepare(root,out,steps):
    a.req(not out.exists(),"output exists")
    src,manifest,bf,com=v.verify_base(root)
    out.mkdir(parents=True)
    name="P8_G_VECTOR_"+str(steps);d=out/name;d.mkdir()
    paths=[rel for _,rel in manifest]
    for rel in paths:
        f=d/rel;f.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/rel,f)
    f=d/"set.usr"; f.write_text(f.read_text()+"\n"+(HERE/"tg_rhs.f").read_text())
    f=d/"ACTIVE_CORE_BK/core/plan4.f";s=tb.patch_plan4(f.read_text())
    marker="      if (if3d) then\n         call cdtp    (wa1,ta1,rxm1,sxm1,txm1,1)"
    s=sz.once(s,marker,"      call tg_accel(ta1,ta2)\n"+marker)
    f.write_text(s)
    f=d/"ACTIVE_CORE_BK/core/navier1.f";f.write_text(tb.patch_navier(f.read_text()))
    if steps!=40000:
        f=d/"set.par"; f.write_text(sz.once(sz.once(f.read_text(),"numSteps = 40000","numSteps = 10"),"writeInterval = 10000","writeInterval = 10"))
    f=d/"set.slurm";s=sz.patch_slurm(f.read_text(),name,steps,32)
    if steps==10:s=sz.once(s,"#SBATCH --time=1-12:00:00","#SBATCH --time=01:00:00")
    # sbatch --chdir sets the working directory, SLURM_SUBMIT_DIR is
    # the original submission directory. Never cd back to it.
    s=sz.once(s,'cd "${SLURM_SUBMIT_DIR:?}"\n','')
    marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
    s=sz.once(s,marker,marker+f'\n'
        'trap \'rc=$?; echo "FATAL capture: rc=$rc line=$LINENO cwd=$PWD" >&2\' ERR\n'
        'echo "capture cwd=$PWD submit_dir=${SLURM_SUBMIT_DIR:-unset}"\n'
        f'[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case working directory"')
    s=s.replace('#SBATCH --nodes=1','#SBATCH --kill-on-invalid-dep=yes\n#SBATCH --nodes=1',1)
    expected=sum(k<=steps for k in SAMPLES)
    s+=f"""
test "$(find . -maxdepth 1 -name 'tg_vector_rank*.dat' | wc -l)" = 32 || fail "vector rank count"
test "$(wc -l < tb_rhs_history.dat)" = {expected} || fail "sample count"
test "$(cat tg_vector_rank*.dat | wc -l)" = {648*expected} || fail "vector row count"
printf '%s\n' 'Stage10G vector capture complete' > TG_COMPLETE
"""
    f.write_text(s)
    conf=json.loads((d/"sf_config.json").read_text());conf.update(steps=steps,ranks=32,ccmt=False,write_interval=10 if steps==10 else 10000,final_time=steps*2e-5,walltime="01:00:00" if steps==10 else "1-12:00:00",stage10g="read-only vector capture")
    if steps==10:conf["milestones"]=[1,2,3,10]
    a.dump(d/"sf_config.json",conf)
    (d/"QH_READY").write_text("Stage10G read-only vector capture; immutable 9R\n")
    sp.write_manifest(d,paths)
    modified={rel for h,rel in manifest if a.sha(d/rel)!=h}
    expected_changes={"set.usr","ACTIVE_CORE_BK/core/plan4.f","ACTIVE_CORE_BK/core/navier1.f","set.slurm","sf_config.json","QH_READY"}
    if steps==10:expected_changes.add("set.par")
    a.req(modified==expected_changes,"unexpected modifications "+str(modified))
    a.req(len(sp.verify(d))==166,"manifest")
    a.req("--ntasks=32\n" in s and "--ntasks-per-node=32\n" in s and not any(k in s for k in ("#SBATCH --account","#SBATCH --qos","#SBATCH --partition")),"Slurm policy")
    subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
    a.dump(out/"QH_PAIR.json",{name:conf})
    (out/"QH_PAIR_READY").write_text(a.sha(out/"QH_PAIR.json")+"\n")
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    print(d,"PREP PASS, 32 ranks, no MPI run")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--previous",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--steps",type=int,choices=(10,40000),default=40000)
    x=p.parse_args();prepare(x.previous,x.out,x.steps)
