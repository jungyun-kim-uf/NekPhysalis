#!/usr/bin/env python3
"""Stage10R: actual global forced-NS transmission factorial, not production CFD."""
import argparse,json,shutil,subprocess
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import Stage9Z as sz
from patch_mms_Q import patch_mms
from manufactured_R import COEFF
from generate_R import generate,generate_dynamic
HERE=Path(__file__).resolve().parent
DT=1.e-5
BETA=1-(1-.01)**(DT/2.e-5)
CASES={
    "R0_HN1_FIXED":(1,False,False),
    "R1_HN5_FIXED":(5,False,False),
    "R2_HN5_LIVE":(5,True,False),
    "R3_HN5_FIXED_INNER":(5,False,True),
    "R4_HN5_LIVE_INNER":(5,True,True),
}
def patch(usr,c,live,inner):
    usr=patch_mms(usr,inner)
    a,b,t=sp.get_sub(usr,"s35ad_axisym8_update")
    i=t.index("c     MMS only: actual raw extraction still recorded; prescribed")
    j=t.index("      if (nid.eq.0) then\n         open(newunit=ne_unit,file='ne_coeff_history.dat',",i)
    code="c     R: exact prescribed or step-zero seed. Raw extraction retained.\n"
    if live:code+="      if (istep.eq.0) then\n"
    for n in range(5):
        code+=f"      s35p8({n+1})={sp.fnum(c[2*n])}\n"
        code+=f"      s35f8({n+1})={sp.fnum(c[2*n+1])}\n"
    if live:code+="      endif\n"
    t=t[:i]+code+"\n"+t[j:]
    usr=usr[:a]+t+usr[b:]
    exact=(HERE/"qm_exact.f").read_text()
    sp.req(usr.count(exact)==1,"unexpected Q analytical evaluator")
    usr=usr.replace(exact,generate(c),1)
    if inner:
        for name in ("qm_pressure","qm_inner_u"):
            a,b,t=sp.get_sub(usr,name)
            sp.req(t.count("call qm_eval(")==1,"inner target hook")
            usr=usr[:a]+t.replace("call qm_eval(","call rm_eval_live(")+usr[b:]
        usr+="\n"+generate_dynamic(c)
    usr=sz.once(usr,"      beta_coeff       = 0.01000000",
                f"      beta_coeff       = {sp.fnum(BETA)}")
    return usr

def prepare(base,out,steps):
    src,rows,bf,com=v.verify_base(base)
    ref=json.loads((HERE/"reference_coeff.json").read_text())
    sp.req(sp.sha(src/"ne_coeff_history.dat")==ref["source_history_sha256"],"coefficient history provenance")
    sp.req(np.array_equal(com[20000],COEFF),"reference coefficient not exact 9R step 20000")
    sp.req(steps in (100,500,1000,2000,4000),"allowed diagnostic steps 100/500/1000/2000/4000")
    sp.req(not out.exists(),"output exists; use new directory")
    out.mkdir(parents=True)
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    confs={}
    interval=steps//4 if steps>=1000 else steps
    for name,(hn,live,inner) in CASES.items():
        d=out/name;d.mkdir()
        for _,rel in rows:
            dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst)
        c=COEFF.copy()
        if hn==1:c[2:]=0.
        f=d/"set.usr";f.write_text(patch(f.read_text(),c,live,inner))
        f=d/"set.par";s=f.read_text()
        s=sz.once(s,"numSteps = 40000",f"numSteps = {steps}")
        s=sz.once(s,"writeInterval = 10000",f"writeInterval = {interval}")
        s=sz.once(s,"dt = 2.00000000e-05",f"dt = {DT:.8e}")
        f.write_text(s)
        f=d/"set.slurm";s=sz.patch_slurm(f.read_text(),name,steps,32)
        s=sz.once(s,'cd "${SLURM_SUBMIT_DIR:?}"\n','')
        marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
        s=sz.once(s,marker,marker+f'\n[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case directory"')
        f.write_text(s);subprocess.run(["bash","-n",str(f)],check=True)
        conf=json.loads((d/"sf_config.json").read_text())
        conf.update(steps=steps,write_interval=interval,dt=DT,beta=BETA,final_time=steps*DT,
                    milestones=[k for k in conf["milestones"] if k<=steps],
                    stage10r=name,activation_step=None,ranks=32,quadrature=16,
                    extraction_radius=1.14,baseline_path=str(base.resolve()),
                    manufactured=True,reference_coeff=c.tolist(),live_feedback=live,
                    reference_harmonic_order=hn,consistent_inner_extension=inner,
                    status="experimental_MPI_unvalidated")
        (d/"sf_config.json").write_text(json.dumps(conf,indent=2))
        (d/"QH_READY").write_text("Stage10R global continuum manufactured diagnostic\n")
        sp.write_manifest(d,[rel for _,rel in rows]);sp.verify(d)
        changed={rel for h,rel in rows if sp.sha(d/rel)!=h}
        sp.req(changed<={"set.par","set.slurm","sf_config.json","QH_READY","set.usr"},"unexpected change")
        sp.req(sp.sha(d/"ACTIVE_CORE_BK/core/plan4.f")==sp.sha(src/"ACTIVE_CORE_BK/core/plan4.f"),"PLAN4 changed")
        confs[name]=conf
        print(name,"PREP PASS",len(rows),"HN",hn,"live",live,"inner",inner,flush=True)
    (out/"QH_PAIR.json").write_text(json.dumps(confs,indent=2))
    (out/"QH_PAIR_READY").write_text(sp.sha(out/"QH_PAIR.json")+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--baseline",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    a.add_argument("--steps",type=int,default=2000)
    x=a.parse_args()
    prepare(x.baseline.resolve(),x.out.resolve(),x.steps)
