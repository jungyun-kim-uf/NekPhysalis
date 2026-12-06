#!/usr/bin/env python3
"""Three independent actual 9R CFD trajectories: control and signed coefficient pulse."""
import argparse,json,shutil,subprocess
from pathlib import Path
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import Stage9Z as sz
CASES={"O3_CONTROL":0,"O3_PLUS":1,"O3_MINUS":-1}
def patch(usr,pulse,sign,eps):
    start,end,b=sp.get_sub(usr,"s35ad_axisym8_update")
    anchor="      if (nid.eq.0) then\n         open(newunit=ne_unit,file='ne_coeff_history.dat',"
    hook=f"""c     O3 one-time diagnostic pulse in committed coefficient state.
      if (istep.eq.{pulse}) then
         do ne_k=1,5
            s35p8(ne_k)=s35p8(ne_k)*(1.0d0
     $         +({sign})*{eps:.8e})
            s35f8(ne_k)=s35f8(ne_k)*(1.0d0
     $         +({sign})*{eps:.8e})
         enddo
         if (nid.eq.0) write(6,*) 'O3 COEFF PULSE',istep
      endif

"""
    hook=hook.replace("e-04","d-04").replace("e-05","d-05")
    # Explicit double precision literal for the specified fixed amplitude.
    hook=hook.replace(f"{eps:.8e}",f"{eps:.8e}".replace("e","d"))
    sp.req(max(map(len,hook.splitlines()))<=72,"fixed form hook")
    b=sz.once(b,anchor,hook+anchor)
    return usr[:start]+b+usr[end:]

def main(x):
    src,manifest,bf,com=v.verify_base(x.baseline)
    sp.req(0<x.pulse<x.steps and x.steps%4==0,"pulse and steps")
    sp.req(not x.out.exists(),"output exists")
    x.out.mkdir(parents=True)
    configs={}
    for name,sign in CASES.items():
        d=x.out/name;d.mkdir()
        for _,rel in manifest:
            dest=d/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/rel,dest)
        f=d/"set.usr";f.write_text(patch(f.read_text(),x.pulse,sign,1e-4))
        f=d/"set.par";s=f.read_text()
        s=sz.once(s,"numSteps = 40000",f"numSteps = {x.steps}")
        s=sz.once(s,"writeInterval = 10000",f"writeInterval = {x.steps//4}")
        f.write_text(s)
        f=d/"set.slurm";s=sz.patch_slurm(f.read_text(),name,x.steps,32)
        s=sz.once(s,'cd "${SLURM_SUBMIT_DIR:?}"\n','')
        marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
        s=sz.once(s,marker,marker+f'\n[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case directory"')
        marker=f"printf '%s\\n' '{x.steps} 32' > QH_COMPLETE"
        s=sz.once(s,marker,'[[ "$(grep -c "O3 COEFF PULSE" qh_runtime.log)" == 1 ]] || fail "pulse coverage"\n'+marker)
        f.write_text(s);subprocess.run(["bash","-n",str(f)],check=True)
        conf=json.loads((d/"sf_config.json").read_text())
        conf.update(steps=x.steps,write_interval=x.steps//4,final_time=x.steps*2e-5,
                    milestones=[k for k in conf["milestones"] if k<=x.steps],stage10o=name,
                    pulse_step=x.pulse,pulse_relative=sign*1e-4,ranks=32)
        (d/"sf_config.json").write_text(json.dumps(conf,indent=2))
        (d/"QH_READY").write_text("O3 coefficient pulse; original PLAN4 and history unchanged\n")
        sp.write_manifest(d,[rel for _,rel in manifest]);sp.verify(d)
        changed={rel for h,rel in manifest if sp.sha(d/rel)!=h}
        sp.req(changed<={"set.usr","set.par","set.slurm","sf_config.json","QH_READY"},"unexpected changes")
        configs[name]=conf
        print(name,"PREP PASS",len(manifest),flush=True)
    (x.out/"QH_PAIR.json").write_text(json.dumps(configs,indent=2))
    (x.out/"QH_PAIR_READY").write_text(sp.sha(x.out/"QH_PAIR.json")+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--baseline",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--steps",type=int,default=20400);p.add_argument("--pulse",type=int,default=20000)
    main(p.parse_args())
