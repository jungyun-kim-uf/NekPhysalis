#!/usr/bin/env python3
"""Create five independent global 32-rank cases from immutable verified 9R."""
from pathlib import Path
import argparse,json,shutil,subprocess
import Stage10A as a
import Stage9Z as sz
import NekPhysalis_stage9V_verify_32 as v
import NekPhysalis_stage9P_all_orders as sp
import operators_M as op
HERE=Path(__file__).resolve().parent
def patch_plan(s):
    # Turn on the operator only after the native cage pressure lift.
    s=sz.once(s,"      call sm_lift_begin(pr)\n",
      "      call sm_lift_begin(pr)\n      call smx_init\n"
      "      call smx_phase(1,1)\n      call smx_visc(wa1,wa2,1)\n")
    s=sz.once(s,"C     add thermal divergence",
      "      call smx_prhs(respr,ta1,ta2)\n\nC     add thermal divergence")
    s=sz.once(s,"         call crespsp  (respr)\n",
      "         call crespsp  (respr)\n         call smx_predictor(respr)\n")
    s=sz.once(s,"         call sm_lift_end(dpr,h1,h2)\n",
      "         call sm_lift_end(dpr,h1,h2)\n         call smx_phase(1,0)\n")
    s=sz.once(s,"         ! compute velocity\n",
      "         ! compute velocity\n         call smx_phase(1,2)\n")
    s=sz.once(s,"         call opadd2       (vx,vy,vz,dv1,dv2,dv3)\n",
      "         call smx_phase(1,0)\n         call opadd2       (vx,vy,vz,dv1,dv2,dv3)\n")
    s=sz.once(s,"         call sm_velocity_check\n",
      "         call smx_post_check\n         call sm_velocity_check\n")
    # ONLY patch cresvsp, not other gradient calls.
    lo=s.index("      subroutine cresvsp (")
    hi=s.index("      subroutine cresvsp_weak (",lo)
    b=s[lo:hi]
    b=sz.once(b,"      call opgrad  (ta1,ta2,ta3,TA4)\n",
      "      call opgrad  (ta1,ta2,ta3,TA4)\n"
      "      call smx_momentum_gradient(ta1,ta2,ta4)\n")
    b=sz.once(b,"      call opadd2  (resv1,resv2,resv3,bfx,bfy,bfz)\n",
      "      call opadd2  (resv1,resv2,resv3,bfx,bfy,bfz)\n"
      "      call smx_visc(resv1,resv2,2)\n")
    return s[:lo]+b+s[hi:]
def prepare(previous,out,steps,order):
    if out.exists():raise FileExistsError(out)
    src,manifest,bf,com=v.verify_base(previous)
    P,blocks=op.make(order);checks=op.preflight(P,blocks)
    op.reference_matrices(P,blocks,v.parse_map((src/"set.usr").read_text(),8))
    out.mkdir(parents=True)
    configs={}
    interval=steps//4
    paths0=[rel for _,rel in manifest]
    for mode in op.CASE_MODES:
        name=op.ALL_MODES[mode]
        d=out/name;d.mkdir()
        paths=paths0.copy()
        for rel in paths:
            target=d/rel;target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,target)
        if mode:
            f=d/"set.usr";f.write_text(f.read_text()+"\n"+(HERE/"smx_operator.f").read_text())
            f=d/"ACTIVE_CORE_BK/core/plan4.f"
            f.write_text(patch_plan(f.read_text()))
            f=d/"ACTIVE_CORE_BK/core/hmholtz.f"
            text=f.read_text()
            text=sz.once(text,"      taxhm=taxhm+(dnekclock()-etime1)\n",
               "      call smx_ax_delta(au,u,helm1,helm2,imesh,isd)\n"
               "      taxhm=taxhm+(dnekclock()-etime1)\n")
            f.write_text(text)
            op.write(d/"SMX_MATRIX.dat",blocks,mode)
            paths.append("SMX_MATRIX.dat")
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
                f'test -s SMX_RHS_HISTORY.dat || fail "missing modified RHS history"\n'
                f'[[ "$(wc -l < SMX_RHS_HISTORY.dat)" == "{steps}" ]] || fail "modified RHS history coverage"\n'
                f'test -s SMX_POST_HISTORY.dat || fail "missing final-state residual history"\n'
                f'[[ "$(wc -l < SMX_POST_HISTORY.dat)" == "{steps//100+3}" ]] || fail "final-state audit coverage"\n'+marker)
        f.write_text(s)
        conf=json.loads((d/"sf_config.json").read_text())
        conf.update(steps=steps,ranks=32,ccmt=False,write_interval=interval,final_time=steps*2e-5,
            milestones=[k for k in conf["milestones"] if k<=steps],walltime="02:00:00" if steps<=1000 else "1-12:00:00",
            stage10m=name,cut_quadrature=order,activation_from_step=1,status="experimental_MPI_unvalidated",
            pressure_rhs="modified physical PPE operator/RHS with native predictor; see mode" if mode else "9R unmodified")
        a.dump(d/"sf_config.json",conf);configs[name]=conf
        (d/"QH_READY").write_text(f"Stage10M {name}, immutable 9R inputs\n")
        sp.write_manifest(d,paths)
        a.req(len(sp.verify(d))==len(paths),"manifest")
        a.req("--ntasks=32\n" in s and "--ntasks-per-node=32\n" in s and "--cpus-per-task=1\n" in s
              and not any(k in s for k in ("#SBATCH --account","#SBATCH --qos","#SBATCH --partition","#SBATCH --array")),"resource policy")
        subprocess.run(["bash","-n",str(f)],check=True)
        changed={rel for h,rel in manifest if a.sha(d/rel)!=h}
        permitted={"set.usr","ACTIVE_CORE_BK/core/plan4.f","ACTIVE_CORE_BK/core/hmholtz.f","set.par","set.slurm","sf_config.json","QH_READY"}
        a.req(changed<=permitted,"unexpected input changes")
        print(name,"PREP PASS",len(paths),"inputs",flush=True)
    a.dump(out/"QH_PAIR.json",configs)
    (out/"QH_PAIR_READY").write_text(a.sha(out/"QH_PAIR.json")+"\n")
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    a.dump(out/"SMX_preflight.json",{"quadrature":order,"tests":checks,"CFD_steps":0,"mode":"input generation only"})
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--previous",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--steps",type=int,choices=(1000,40000),default=1000);p.add_argument("--order",type=int,choices=(48,64),default=48)
    x=p.parse_args();prepare(x.previous,x.out,x.steps,x.order)
