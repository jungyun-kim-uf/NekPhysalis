#!/usr/bin/env python3
"""Stage10S fixed HN5 continuum verification; not a production solver.
Reuse the completed R1 both-cage nodal case. Toggle constraints and integrate
the same continuous manufactured body load, independently of the CFD residual.
"""
import argparse, json, shutil, subprocess
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import Stage9Z as sz
from manufactured_R import COEFF
HERE=Path(__file__).resolve().parent
CASES={
    "S0_FREE_NODAL": (False,False,False),
    "S1_U_ONLY_NODAL": (True,False,False),
    "S2_P_ONLY_NODAL": (False,True,False),
    "S3_BOTH_WEAK_LOAD": (True,True,True),
    "S4_FREE_WEAK_LOAD": (False,False,True),
}
MANIFEST="7cf48ff1c2d9807f861fe84da138a35d9ff8623ed880cd28e8cb2d6c2defedf2"
FINAL="1dd8345cbadab4c4aed3efc725e26fc457052385d4836a753fd4cdc64090c164"
P_CALLS=["         call sm_rhs_save(respr)\n",
         "         call sm_lift_end(dpr,h1,h2)\n",
         "         call sm_post_pressure\n",
         "      call sm_lift_begin(pr)\n"]
U_CALL="         call sm_velocity_check\n"
INJECT="""      if (ifield.eq.1) then
         call physalis_inject_cage_bc_bcdirvc(
     $      tmp1,tmp2,tmp3,mask1,mask2,mask3,nel)
      endif
"""
def patch_usr(s,weak):
    a,b,t=sp.get_sub(s,"userf")
    t=sz.once(t,"      real qm_u,qm_v,qm_p\n",
      "      real qm_u,qm_v,qm_p\n      logical ss_warn\n"
      "      save ss_warn\n      data ss_warn /.false./\n")
    # Use actual native coordinates even if NEKUSE has not been updated.
    # Warn once per rank if old NEKUSE path would differ.
    replacement="""      e=gllel(eg)
      if (.not.ss_warn.and.
     $   (abs(x-xm1(ix,iy,iz,e))+abs(y-ym1(ix,iy,iz,e))
     $    .gt.1.d-12)) then
         write(6,*) 'S NEKUSE coordinate discrepancy',nid,eg,
     $       ix,iy,x,y,xm1(ix,iy,iz,e),ym1(ix,iy,iz,e)
         ss_warn=.true.
      endif
"""
    if weak:
        replacement+="      call ss_projected_load(ix,iy,iz,eg,ffx,ffy)\n"
    else:
        replacement+="""      call qm_eval(xm1(ix,iy,iz,e),ym1(ix,iy,iz,e),
     $      qm_u,qm_v,qm_p,ffx,ffy)
"""
    t=sz.once(t,"      call qm_eval(x,y,qm_u,qm_v,qm_p,ffx,ffy)\n",replacement)
    s=s[:a]+t+s[b:]
    s=sz.once(s,"      if (sf_step.eq.1000) sf_want=.true.",
                "      if (sf_step.eq.1000) sf_want=.true.\n"
                "      if (sf_step.eq.2000) sf_want=.true.")
    if weak:s+="\n"+(HERE/"ss_projected_load.f").read_text()
    return s

def prepare(source,out):
    src=source/"R1_HN5_FIXED"
    sp.req(sp.sha(src/"QH_INPUT_SHA256.txt")==MANIFEST,"not the completed R1 input manifest")
    rows=sp.verify(src);sp.req(len(rows)==166,"R1 input count")
    sp.req((src/"QH_COMPLETE").read_text().strip()=="2000 32","R1 incomplete")
    sp.req(sp.sha(src/"set0.f00004")==FINAL,"R1 final checkpoint changed")
    cfg=json.loads((src/"sf_config.json").read_text())
    sp.req(cfg["steps"]==2000 and cfg["dt"]==1e-5 and not cfg["live_feedback"] and not cfg["consistent_inner_extension"] and np.array_equal(cfg["reference_coeff"],COEFF),"wrong R1 config")
    sp.req(sp.sha(source/"QH_PAIR.json")==(source/"QH_PAIR_READY").read_text().strip(),"R pair manifest")
    sp.req(not out.exists(),"output exists; use new directory")
    out.mkdir(parents=True)
    shutil.copy2(source/"bf_reference_t0p4.npz",out/"bf_reference_t0p4.npz")
    confs={}
    for name,(u,p,weak) in CASES.items():
        d=out/name;d.mkdir()
        for _,rel in rows:
            dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst)
        usr=d/"set.usr";usr.write_text(patch_usr(usr.read_text(),weak))
        plan=d/"ACTIVE_CORE_BK/core/plan4.f";s=plan.read_text()
        if not p:
            for line in P_CALLS:s=sz.once(s,line,"")
        if not u:
            s=sz.once(s,U_CALL,"")
            b=d/"ACTIVE_CORE_BK/core/bdry.f"
            b.write_text(sz.once(b.read_text(),INJECT,
                         "c     S diagnostic: internal U injection disabled.\n"))
        plan.write_text(s)
        sl=d/"set.slurm";s=sl.read_text().replace("R1_HN5_FIXED",name)
        # Only omit checks for diagnostics that were deliberately disabled.
        if not p:
            for fn in ("sm_pressure_history.dat","sm_pressure_cage_history.dat","sm_core_history.dat"):
                s=sz.once(s,next(l+"\n" for l in s.splitlines() if l.startswith("test -s "+fn)),"")
        if not u:
            s=sz.once(s,next(l+"\n" for l in s.splitlines() if l.startswith("test -s sm_velocity_history.dat")),"")
        sl.write_text(s);subprocess.run(["bash","-n",str(sl)],check=True)
        cc=cfg.copy()
        cc.update(stage10s=name,stage10r=name,velocity_cage_active=u,pressure_cage_active=p,
                  weak_continuum_load=weak,source_R1=str(src.resolve()),
                  milestones=sorted(set(cfg["milestones"]+[2000])),
                  status="manufactured_diagnostic_MPI_unvalidated")
        (d/"sf_config.json").write_text(json.dumps(cc,indent=2))
        (d/"QH_READY").write_text("Stage10S fixed HN5 diagnostic; not production\n")
        sp.write_manifest(d,[rel for _,rel in rows]);sp.verify(d)
        changed={rel for h,rel in rows if sp.sha(d/rel)!=h}
        allowed={"set.usr","set.slurm","sf_config.json","QH_READY"}
        if not p or not u:allowed.add("ACTIVE_CORE_BK/core/plan4.f")
        if not u:allowed.add("ACTIVE_CORE_BK/core/bdry.f")
        sp.req(changed<=allowed,"unexpected input changes")
        confs[name]=cc
        print(name,"PREP PASS",len(rows),"U",u,"P",p,"weak",weak,flush=True)
    (out/"QH_PAIR.json").write_text(json.dumps(confs,indent=2))
    (out/"QH_PAIR_READY").write_text(sp.sha(out/"QH_PAIR.json")+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();prepare(a.source.resolve(),a.out.resolve())
