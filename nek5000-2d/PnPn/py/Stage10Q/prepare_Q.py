#!/usr/bin/env python3
"""Stage10Q: actual PNPN paired analytical cage experiment.
Only the pre-pressure lift changes; BDF/AB, masks for velocity, coefficient
extraction, force, mesh, original core and pressure solver are untouched.
"""
import argparse,json,shutil,subprocess
from pathlib import Path
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import Stage9Z as sz
from patch_mms_Q import patch_mms
from manufactured_Q import COEFF

def patch_usr(usr,start):
    a,b,t=sp.get_sub(usr,"sm_lift_begin")
    assert start>=1
    decl="""      integer qi(lx1,ly1,lz1,lelv)
      integer qc(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ qi,qc
      integer qcnt,qbad,qfu
      real qmin,qmax
"""
    t=sz.once(t,"      integer n,e,i,j,k,h,cnt\n",decl+"      integer n,e,i,j,k,h,cnt\n")
    hook=f"""c     Q: co-locate analytical pressure with EXISTING velocity cage.
c     Original interior cage fixes gauge; no extra physical U nodes.
c     All pressure targets are applied before AXHELM / HSOLVE.
      if (istep.ge.{start}) then
         call rzero(wk,n)
         h=0
         do e=1,nelv
         do k=1,lz1
         do j=1,ly1
         do i=1,lx1
            h=h+1
            if (qc(i,j,k,e).eq.1.and.qi(i,j,k,e).eq.0)
     $         wk(h)=1.0
         enddo
         enddo
         enddo
         enddo
         call dsop(wk,'MAX',lx1,ly1,lz1)
         qcnt=0
         qbad=0
         qmin=1.0d30
         qmax=0.0
         h=0
         do e=1,nelv
         do k=1,lz1
         do j=1,ly1
         do i=1,lx1
            h=h+1
            if (wk(h).lt.0.5) cycle
            xx=ym1(i,j,k,e)-xp
            yy=-yp
            zz=xm1(i,j,k,e)-zp
            rr=sqrt(xx*xx+yy*yy+zz*zz)
c           This experiment is limited to verified 9R geometry.
            if (rr/aa.lt.1.0d0-1.d-10.or.
     $          rr/aa.ge.1.14d0.or.base(h).lt.0.5.or.
     $          sel(h).gt.0.5.or.mark(h).gt.0.5) then
               qbad=qbad+1
            else
               call s35ad_axisym8_press(xx,yy,zz,rr,aa,pt)
               call physalis_sp_pressure_frame_shift(xx,yy,zz,ps)
               tar(h)=pt+ps
               sel(h)=1.0
               qcnt=qcnt+1
               qmin=min(qmin,rr/aa)
               qmax=max(qmax,rr/aa)
            endif
         enddo
         enddo
         enddo
         enddo
         qcnt=iglsum(qcnt,1)
         qbad=iglsum(qbad,1)
         qmin=glmin(qmin,1)
         qmax=glmax(qmax,1)
         if (qbad.ne.0.or.qcnt.le.0) then
            if (nid.eq.0) write(6,*) 'Q FATAL cage',qcnt,qbad
            call exitt
         endif
         if (nid.eq.0) then
            open(newunit=qfu,file='sq_outer_p_history.dat',
     $           status='unknown',position='append')
            write(qfu,'(2I10,1p3e24.15)') istep,qcnt,
     $        time,qmin,qmax
            close(qfu)
         endif
      endif
"""
    sp.req(max(map(len,hook.splitlines()))<=72,"fixed-form hook")
    t=sz.once(t,"      shift=sd/sw\n", "      shift=sd/sw\n"+hook)
    return usr[:a]+t+usr[b:]

def prepare(base,out,steps,mode):
    src,rows,bf,com=v.verify_base(base)
    sp.req(steps>0 and steps%100==0,"steps must be positive multiple of 100")
    sp.req(not out.exists(),"output exists, choose fresh directory")
    if mode in ("short","suite","mms"):
        sp.req(steps<=10000,"use matched mode for long test")
        cases={}
        if mode in ("short","suite"):
            cases.update({"Q0_CONTROL":None,"Q1_COLOCATED":1})
        if mode in ("mms","suite"):
            cases.update({"Q3_MMS_BASE":None,"Q4_MMS_PAIRED":1,"Q5_MMS_CONSISTENT":1})
    elif mode=="matched":
        sp.req(steps==20000 or steps==40000,"matched mode requires 20000 or 40000 steps")
        cases={"Q1_COLOCATED":1}
    elif mode=="pulse":
        sp.req(steps==20400,"mature pulse mode requires 20400 steps")
        cases={"Q2_DELAYED_PAIRED":20001}
    else: raise ValueError(mode)
    # The short control uses identical output cadence and equations.
    # The matched runs use the verified 9R fields as existing control.
    # No state copied into the new solver.
    out.mkdir(parents=True)
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    cfgs={}
    for name,start in cases.items():
        d=out/name;d.mkdir()
        for _,rel in rows:
            dest=d/rel;dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dest)
        mms="_MMS_" in name
        f=d/"set.usr"
        if start is not None or mms:
            code=f.read_text()
            if start is not None:code=patch_usr(code,start)
            if mms:code=patch_mms(code,name=="Q5_MMS_CONSISTENT")
            f.write_text(code)
        interval=10000 if mode in ("matched","pulse") else steps
        f=d/"set.par";s=f.read_text()
        s=sz.once(s,"numSteps = 40000",f"numSteps = {steps}")
        s=sz.once(s,"writeInterval = 10000",f"writeInterval = {interval}")
        f.write_text(s)
        f=d/"set.slurm";s=sz.patch_slurm(f.read_text(),name,steps,32)
        s=sz.once(s,'cd "${SLURM_SUBMIT_DIR:?}"\n','')
        marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
        s=sz.once(s,marker,marker+f'\n[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case directory"')
        marker=f"printf '%s\\n' '{steps} 32' > QH_COMPLETE"
        if start is not None:
            s=sz.once(s,marker,f'test -s sq_outer_p_history.dat || fail "no Q outer cage records"\n'+marker)
        f.write_text(s);subprocess.run(["bash","-n",str(f)],check=True)
        conf=json.loads((d/"sf_config.json").read_text())
        conf.update(steps=steps,write_interval=interval,final_time=steps*2e-5,
             milestones=[k for k in conf["milestones"] if k<=steps],stage10q=name,
             activation_step=start,mode=mode,ranks=32,quadrature=16,
             extraction_radius=1.14,baseline_path=str(base.resolve()),
             manufactured=mms, prescribed_coeff=COEFF.tolist() if mms else None,
             consistent_inner_extension=name=="Q5_MMS_CONSISTENT")
        (d/"sf_config.json").write_text(json.dumps(conf,indent=2))
        (d/"QH_READY").write_text("Stage10Q actual PNPN pressure cage experiment\n")
        sp.write_manifest(d,[rel for _,rel in rows]);sp.verify(d)
        changed={rel for h,rel in rows if sp.sha(d/rel)!=h}
        expected={"set.par","set.slurm","sf_config.json","QH_READY"}
        if start is not None or mms:expected.add("set.usr")
        sp.req(changed<=expected,"unexpected source modifications: "+str(changed-expected))
        sp.req(sp.sha(d/"ACTIVE_CORE_BK/core/plan4.f")==sp.sha(src/"ACTIVE_CORE_BK/core/plan4.f"),"PLAN4 changed")
        cfgs[name]=conf
        print(name,"PREP PASS",len(rows),"activation",start,flush=True)
    (out/"QH_PAIR.json").write_text(json.dumps(cfgs,indent=2))
    (out/"QH_PAIR_READY").write_text(sp.sha(out/"QH_PAIR.json")+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--steps",type=int,default=1000)
    p.add_argument("--mode",choices=("suite","short","mms","matched","pulse"),default="suite")
    x=p.parse_args();prepare(x.baseline.resolve(),x.out.resolve(),x.steps,x.mode)
