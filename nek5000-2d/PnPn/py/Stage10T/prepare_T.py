#!/usr/bin/env python3
"""Generate two actual 9R CFD branches; no BF values enter the solver."""
import argparse,json,shutil,subprocess
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import Stage9Z as sz
from radial_T import CASES,radial_weights
from model_O import rule

def lit(x):
    return f"{x:.17e}".replace("e","d")

def patch(usr,qs,start):
    a,b,block=sp.get_sub(usr,"s35ad_axisym8_update")
    n=len(qs)-1
    weights=radial_weights(qs)
    decl=f"""      real tt_pc(5,{n}),tt_fc(5,{n})
      real tt_p0,tt_f0
      integer tt_j,tt_unit
"""
    marker="      logical s35cache\n"
    block=sz.once(block,marker,decl+marker)
    anchor="      s35pbar=0.0\n"
    block=sz.once(block,anchor,f"""c     T: all extra shell samples from the SAME current numerical field.
      if (istep.ge.{start}) then
         call tt_extra_spheres(s35a,s35rho,s35mu,tt_pc,tt_fc)
      endif
"""+anchor)
    hook=f"""c     T: radial intercept of original scalar-product coefficients.
      if (istep.ge.{start}) then
         tt_p0=s35pr8(s35n)
         tt_f0=s35fr8(s35n)
         s35pr8(s35n)={lit(weights[0])}*tt_p0
         s35fr8(s35n)={lit(weights[0])}*tt_f0
"""
    for j,w in enumerate(weights[1:],1):
        for sym,arr in (("pr","pc"),("fr","fc")):
            hook+=f"""         s35{sym}8(s35n)=s35{sym}8(s35n)+
     $        ({lit(w)})*tt_{arr}(s35n,{j})
"""
    hook+="""         if (s35pr8(s35n).ne.s35pr8(s35n).or.
     $       s35fr8(s35n).ne.s35fr8(s35n).or.
     $       abs(s35pr8(s35n))+abs(s35fr8(s35n))
     $       .gt.1.d8) call exitt
         if (nid.eq.0) then
            open(newunit=tt_unit,file='tt_shell_coeff.dat',
     $           status='unknown',position='append')
            write(tt_unit,'(3I9,1p2e25.16)')
     $           istep,s35n,1,tt_p0,tt_f0
            do tt_j=1,"""+str(n)+"""
               write(tt_unit,'(3I9,1p2e25.16)')
     $           istep,s35n,tt_j+1,tt_pc(s35n,tt_j),
     $                            tt_fc(s35n,tt_j)
            enddo
            close(tt_unit)
         endif
      endif
"""
    # Original relaxation operation stays exactly as archived.
    block=sz.once(block,"         s35blend=beta_coeff\n",hook+"         s35blend=beta_coeff\n")
    new=usr[:a]+block+usr[b:]
    # Reuse exactly the native interpolation implementation, but independent
    # SAVE/caches for each fixed radius. Never change the original cached sampler.
    _,_,sampler=sp.get_sub(usr,"es_native_extract")
    for j,q in enumerate(qs[1:],1):
        new+="\n"+sampler.replace("subroutine es_native_extract",f"subroutine tt_native_{j}",1)
    # Reuse the actual scalar-product formulas verbatim, not a new normalization.
    orig=usr[a:b]
    formulas=orig[orig.index("      s35pbar=0.0\n"):orig.index("         s35blend=beta_coeff\n")]
    formulas=formulas.replace("s35pr8(s35n)","cp(s35n)").replace("s35fr8(s35n)","cf(s35n)")
    scalar="""      subroutine tt_scalar(s35gx,s35gw,s35rs,s35a,
     $ s35rho,s35mu,s35uz,s35ur,s35pp,cp,cf)
      integer s35ng
      parameter(s35ng=96)
      real s35gx(s35ng),s35gw(s35ng)
      real s35uz(s35ng),s35ur(s35ng),s35pp(s35ng)
      real cp(5),cf(5),s35a,s35rs,s35rho,s35mu,s35nu
      real s35pbar,s35wsum,s35sp,s35su,s35uth
      real s35y,s35dy,s35st,s35x,s35w
      real s35roa,s35aor,s35fn,s35ap,s35bp
      real s35au,s35bu,s35det,s35gn,s35hn
      real s35ps,s35us,s35pi
      integer s35i,s35n
      s35nu=s35mu/s35rho
      s35pi=4.0*atan(1.0)
"""
    # 'nid' is only in the singular-case print; use unconditional fatal
    # without introducing unrelated TOTAL common blocks in the scalar routine.
    formulas=formulas.replace("            if (nid.eq.0) write(6,'(A,I4)')","            write(6,'(A,I4)')")
    scalar+=formulas+"      enddo\n      return\n      end\n"
    new+="\n"+scalar
    extra=f"""      subroutine tt_extra_spheres(a,rho,mu,pc,fc)
      include 'SIZE'
      include 'TOTAL'
      real a,rho,mu,pc(5,{n}),fc(5,{n})
      real gg(96,{n}),ww(96,{n}),q({n})
      real uz(96),ur(96),pp(96),rs
      integer j,k,iu
      save gg,ww,q
"""
    for j,q in enumerate(qs[1:],1):
        m,w=rule(q,16)
        sp.req(len(m)==96 and abs(w.sum()-2)<1e-12,"extra shell rule")
        extra+=f"      data q({j}) /{lit(q)}/\n"
        for name,arr in (("gg",m),("ww",w)):
            # Four chunks of 24 entries (fixed-form, independent DATA).
            for lo in (1,25,49,73):
                hi=lo+23
                extra+=f"      data ({name}(k,{j}),k={lo},{hi}) /\n"
                extra+="".join(f"     $ {lit(x)}{',' if i<23 else '/'}\n" for i,x in enumerate(arr[lo-1:hi]))
    extra+="""      if (nid.eq.0.and.
     $   (mod(istep,100).eq.0.or.lastep.eq.1)) then
         open(newunit=iu,file='tt_shell_samples.dat',
     $        status='unknown',position='append')
      endif
"""
    for j,q in enumerate(qs[1:],1):
        extra+=f"""      rs=a*q({j})
      call tt_native_{j}(96,gg(1,{j}),rs,uz,ur,pp)
      call tt_scalar(gg(1,{j}),ww(1,{j}),rs,a,rho,mu,
     $               uz,ur,pp,pc(1,{j}),fc(1,{j}))
      if (nid.eq.0.and.
     $   (mod(istep,100).eq.0.or.lastep.eq.1)) then
         do k=1,96
            write(iu,'(3I9,1p6e25.16)')
     $       istep,{j+1},k,q({j}),gg(k,{j}),ww(k,{j}),
     $       uz(k),ur(k),pp(k)
         enddo
      endif
"""
    extra+="""      if (nid.eq.0.and.
     $   (mod(istep,100).eq.0.or.lastep.eq.1)) close(iu)
      return
      end
"""
    new+="\n"+extra
    for line in (decl+hook+scalar+extra).splitlines():
        if not line.startswith("c"): sp.req(len(line)<=72, "fixed-form line too long: "+line)
    return new

def prepare(base,out,steps,start):
    sp.req(steps in (1000,20000) and 0<start<steps and start%100==0,
           "use steps=1000 or 20000, activation multiple of 100")
    src,manifest,bf,com=v.verify_base(base)
    sp.req(sp.sha(src/"ne_coeff_history.dat")=="f7559f53cfedca38812351e137e14604ded2ae57b7a6a03341ab467cebefa501","9R coefficient history hash mismatch")
    sp.req(not out.exists(),"output exists: use new directory")
    out.mkdir(parents=True)
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    # A compact, independently hash-verified pre-activation trajectory.
    h,raw,comm,last,rec=sp.coefficient_history(src)
    np.savez(out/"T_BASELINE_COEFF.npz",raw=raw[:steps+1],committed=comm[:steps+1])
    cfg={}
    for name,qs in CASES.items():
        d=out/name;d.mkdir()
        for _,rel in manifest:
            dest=d/rel;dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dest)
        f=d/"set.usr";f.write_text(patch(f.read_text(),qs,start))
        f=d/"set.par";s=f.read_text()
        s=sz.once(s,"numSteps = 40000",f"numSteps = {steps}")
        s=sz.once(s,"writeInterval = 10000",f"writeInterval = {steps//4}")
        f.write_text(s)
        f=d/"set.slurm";s=sz.patch_slurm(f.read_text(),name,steps,32)
        s=sz.once(s,'cd "${SLURM_SUBMIT_DIR:?}"\n','')
        marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
        s=sz.once(s,marker,marker+f'\n[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case directory"')
        marker=f"printf '%s\\n' '{steps} 32' > QH_COMPLETE"
        s=sz.once(s,marker,
            'test -s tt_shell_coeff.dat && test -s tt_shell_samples.dat || fail "missing T shell records"\n'+marker)
        f.write_text(s);subprocess.run(["bash","-n",str(f)],check=True)
        cc=json.loads((d/"sf_config.json").read_text())
        cc.update(stage10t=name,steps=steps,write_interval=steps//4,final_time=steps*2e-5,
             extraction_radius=1.14,extra_radii=list(qs[1:]),shell_radii=list(qs),
             radial_weights=radial_weights(qs).tolist(),activation_step=start,
             milestones=[k for k in cc["milestones"] if k<=steps],
             status="experimental_radial_bias_MPL_runtime_unvalidated")
        (d/"sf_config.json").write_text(json.dumps(cc,indent=2))
        (d/"QH_READY").write_text("Stage10T actual Re100 radial intercept; Original Lamb and PLAN4 unchanged\n")
        sp.write_manifest(d,[rel for _,rel in manifest]);sp.verify(d)
        changed={rel for hh,rel in manifest if sp.sha(d/rel)!=hh}
        sp.req(changed<={"set.usr","set.par","set.slurm","sf_config.json","QH_READY"},
               "unexpected input change")
        cfg[name]=cc
        print(name,"PREP PASS",len(manifest),flush=True)
    (out/"QH_PAIR.json").write_text(json.dumps(cfg,indent=2))
    (out/"QH_PAIR_READY").write_text(sp.sha(out/"QH_PAIR.json")+"\n")
    (out/"T_BASELINE_COEFF.sha256").write_text(sp.sha(out/"T_BASELINE_COEFF.npz")+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--steps",type=int,default=20000)
    p.add_argument("--activation",type=int,default=18000)
    a=p.parse_args()
    prepare(a.baseline.resolve(),a.out.resolve(),a.steps,a.activation)
