#!/usr/bin/env python3
"""Stage9T: four controlled 32-rank pressure-source ablations from exact 9R.
No physical velocity forcing, no post-solve replacement, no new par keys.
Experimental fictitious-interior source modification, not a validated method.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(k,"1")
import argparse, hashlib, json, re, shutil, subprocess, traceback
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9R_combined_32 as sr
NAMES={"P8_T_BDF_EXPLICIT":1,"P8_T_VISCOUS":2,
       "P8_T_BOTH_HARD":3,"P8_T_BOTH_SMOOTH":4}
BASE="P8_HARMONIC_HN5_DIV_TARGET"
BASE_MANIFEST="e71a9b6017ee63c7661e4d9bc1aff822b48af03c757aebe168f6adcddc10a86d"
FIELDS={20000:"a97a07c3d1d4edfec206658e455f558d9b3c77244b044b4b200353b21c50d387",
        40000:"7ee46adeaa3055c0e9fa103416cd04604f0794b1cd3976039b817ffadc99bd2a"}
BF_HASH="f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350"
DT=2e-5
STEPS=40000
req=sp.req
HELPER="c-----------------------------------------------------------------------\n      subroutine st9t_source(tz,tr,st_wz,st_wr)\nc     Experimental pressure RHS only, before assembly.\nc     Do not alter BFX/BFY, velocity, pressure or physical masks.\n      include 'SIZE'\n      include 'TOTAL'\n      integer stn,stmode\n      parameter(stn=lx1*ly1*lz1*lelv,stmode=MODE)\n      real tz(stn),tr(stn),st_wz(stn),st_wr(stn)\n      real dzs(stn),drs(stn),dts(stn),pz(stn),prr(stn)\n      save dzs,drs,dts,pz,prr\n      integer mi(lx1,ly1,lz1,lelv),mc(lx1,ly1,lz1,lelv)\n      common /physalis_masks_u/ mi,mc\n      real xp,yp,zp,up,vp,wp,ox,oy,oz,aa,rhop\n      common /physalis_particle/ xp,yp,zp,up,vp,wp,\n     $ ox,oy,oz,aa,rhop\n      integer n,e,i,j,k,h,fu,ic\n      real ss,wb,wv,st_bz,st_br,ddz,ddr,den,mm\n      real bn,vn,dn,rn\n      logical audit\n      if (.not.ifaxis.or.if3d.or..not.ifsplit.or.ifstrs)\n     $ call exitt\n      if (aa.le.0.0) call exitt\n      n=lx1*ly1*lz1*nelv\n      audit=istep.le.3.or.mod(istep,100).eq.0\n      if (audit) then\n         call rzero(dzs,n)\n         call rzero(drs,n)\n         call rzero(dts,n)\n      endif\n      h=0\n      ic=0\n      bn=0.0\n      vn=0.0\n      dn=0.0\n      do e=1,nelv\n      do k=1,lz1\n      do j=1,ly1\n      do i=1,lx1\n         h=h+1\n         if (mi(i,j,k,e).ne.1) cycle\nc        Strict physical interior, never exterior cage.\n         ss=sqrt((xm1(i,j,k,e)-zp)**2+\n     $      (ym1(i,j,k,e)-xp)**2+yp**2)/aa\n         if (ss.gt.1.0+1.d-12) call exitt\n         ic=ic+1\n         wb=1.0\n         wv=1.0\n         if (stmode.eq.1.or.stmode.eq.3) wb=0.0\n         if (stmode.eq.2.or.stmode.eq.3) wv=0.0\n         if (stmode.eq.4) then\n            ss=max(0.0,min(1.0,ss))\n            wb=ss*ss*(3.0-2.0*ss)\n            wv=wb\n         endif\n         den=vtrans(i,j,k,e,1)\n         if (den.le.0.0) call exitt\n         st_bz=bfx(i,j,k,e)/den\n         st_br=bfy(i,j,k,e)/den\n         ddz=(wb-1.0)*st_bz-(wv-1.0)*st_wz(h)\n         ddr=(wb-1.0)*st_br-(wv-1.0)*st_wr(h)\n         tz(h)=tz(h)+ddz\n         tr(h)=tr(h)+ddr\n         if (audit) then\n            dzs(h)=ddz\n            drs(h)=ddr\n            mm=bm1(i,j,k,e)\n            if (mm.gt.0.0) then\n               bn=bn+(st_bz*st_bz+st_br*st_br)/mm\n               vn=vn+(st_wz(h)**2+st_wr(h)**2)/mm\n               dn=dn+(ddz*ddz+ddr*ddr)/mm\n            endif\n         endif\n      enddo\n      enddo\n      enddo\n      enddo\n      if (audit) then\nc        Exact change to assembled VOLUME source at free pressure DOFs.\nc        Excludes surface terms and subsequent ORTHO.\n         call opdssum(dzs,drs,dts)\n         call col2(dzs,binvm1,n)\n         call col2(drs,binvm1,n)\n         call cdtp(pz,dzs,rxm1,sxm1,txm1,1)\n         call cdtp(prr,drs,rym1,sym1,tym1,1)\n         call add2(pz,prr,n)\n         call dssum(pz,lx1,ly1,lz1)\n         call col2(pz,pmask,n)\n         rn=sqrt(max(0.0,glsc3(pz,pz,vmult,n)/volvm1))\n         ic=iglsum(ic,1)\n         bn=sqrt(max(0.0,glsum(bn,1)))\n         vn=sqrt(max(0.0,glsum(vn,1)))\n         dn=sqrt(max(0.0,glsum(dn,1)))\n         if (ic.le.0) call exitt\n         if (nid.eq.0) then\n            open(newunit=fu,file='st9t_source_history.dat',\n     $       status='unknown',position='append')\n            write(fu,'(3i10,1p5e24.15)') istep,stmode,ic,\n     $       time,bn,vn,dn,rn\n            close(fu)\n         endif\n      endif\n      return\n      end\n"

def patch_core(text):
    start=text.index("      subroutine crespsp (respr)")
    end=text.index("      subroutine cresvsp (",start)
    chunk=text[start:end]
    anchor="      call opdssum (ta1,ta2,ta3)"
    req(chunk.count(anchor)==1,"pressure source assembly anchor mismatch")
    chunk=chunk.replace(anchor,
        "      call st9t_source(ta1,ta2,wa1,wa2)\n"+anchor)
    return text[:start]+chunk+text[end:]

def prepare(args):
    prev=args.previous.resolve();root=args.out.resolve();src=prev/BASE
    req(not root.exists(),"output exists; never overwrite a previous run")
    req(sp.sha(src/"QH_INPUT_SHA256.txt")==BASE_MANIFEST,"not exact archived 32-rank 9R manifest")
    rows=sp.verify(src);req(len(rows)==166,"9R input count")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 32","9R not completed at 32 ranks")
    for k,h in FIELDS.items():req(sp.sha(src/f"set0.f{k//10000:05d}")==h,"9R binary identity")
    bf=args.bf_npz or prev/"bf_reference_t0p4.npz"
    req(bf.is_file(),"missing BF reference NPZ")
    req(sp.sha(bf)==BF_HASH,"BF not exact archived 9R reference")
    sr.validate_bf(bf)
    usr=(src/"set.usr").read_text()
    corepath="ACTIVE_CORE_BK/core/plan4.f"
    core=(src/corepath).read_text()
    patched=patch_core(core)
    req("st9t_source" not in usr,"source already patched")
    req("subroutine so_prepare_graddiv" not in usr,"unexpected 9O correction")
    # Validate all source and reference data before creating output.
    sp.ACTIVE_HN=5
    _,_,com,last,rec=sp.coefficient_history(src)
    req(last==STEPS and rec<1e-10,"9R history invalid")
    grid=sp.common_grid();mu,w=sp.gauss_wall()
    refs={}
    for k in FIELDS:
        f=sp.Field(src/f"set0.f{k//10000:05d}")
        req(f.step==k and f.n==9 and f.affine and abs(f.time-k*DT)<1e-8,"9R binary format")
        refs[k]=(f.affine_sample(grid[:,:2]),f.wall(mu),f.time,com[k])
    root.mkdir(parents=True)
    shutil.copy2(bf,root/"bf_reference_t0p4.npz")
    for k,(data,wall,time,coeff) in refs.items():
        np.savez(root/f"reference_9R_t{k:06d}.npz",grid=grid,data=data,
                 wall=wall,mu=mu,w=w,time=time,coeff=coeff)
    refnames=["bf_reference_t0p4.npz"]+[f"reference_9R_t{k:06d}.npz" for k in FIELDS]
    (root/"ST_REFERENCE_SHA256.txt").write_text("".join(sp.sha(root/n)+"  "+n+"\n" for n in refnames))
    cfg={}
    for name,mode in NAMES.items():
        d=root/name;d.mkdir()
        for _,rel in rows:
            dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst)
        (d/corepath).write_text(patched)
        (d/"set.usr").write_text(usr.rstrip()+"\n"+HELPER.replace("MODE",str(mode)))
        sl=(d/"set.slurm").read_text()
        sl=sp.once(sl,"#SBATCH --job-name=SN9R_COMBINED",f"#SBATCH --job-name=SN9T_{mode}")
        sl=sp.once(sl,'echo "SN9R P8_HARMONIC_HN5_DIV_TARGET cold-start, ranks=32"',
            f'echo "SN9T {name} cold-start, ranks=32"')
        sl=sp.once(sl,"test -s sm_core_history.dat || fail \"missing core check\"",
            "test -s sm_core_history.dat || fail \"missing core check\"\n"
            "test -s st9t_source_history.dat || fail \"missing source audit\"")
        (d/"set.slurm").write_text(sl)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        c=json.loads((d/"sf_config.json").read_text())
        c.update(stage9t_variant=name,stage9t_mode=mode,source_case="9R",
                 status="experimental_pressure_source_ablation",
                 pressure_rhs=f"Stage9T interior source mode {mode}")
        sp.dump(d/"sf_config.json",c)
        prov=json.loads((d/"QH_CORE_PROVENANCE.json").read_text())
        prov.update(stage9t_parent_plan4_sha256=sp.sha(src/corepath),
                    stage9t_plan4_sha256=sp.sha(d/corepath),
                    stage9t_change="single preassembly pressure source call")
        sp.dump(d/"QH_CORE_PROVENANCE.json",prov)
        (d/"QH_READY").write_text(f"Stage9T {name}; 32 ranks; pressure source experiment\n")
        sp.write_manifest(d,[rel for _,rel in rows])
        cfg[name]=c
    sp.dump(root/"QH_PAIR.json",cfg)
    (root/"QH_PAIR_READY").write_text(sp.sha(root/"QH_PAIR.json")+"\n")
    check(root)

def check(root):
    req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"configuration checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(set(cfg)==set(NAMES),"missing case")
    for h,n in sp.readmanifest(root/"ST_REFERENCE_SHA256.txt"):
        req(sp.sha(root/n)==h,"reference checksum")
    for name,mode in NAMES.items():
        d=root/name;c=cfg[name]
        req(c["ranks"]==32 and c["steps"]==STEPS and c["dt"]==DT and c["order"]==8 and
            c["pressure_order"]==8 and c["active_hn"]==5 and not c["ccmt"] and
            c["stage9t_mode"]==mode,"case configuration")
        req(len(sp.verify(d))==166,"manifest length")
        req(f"stmode={mode})" in (d/"set.usr").read_text(),"mode mismatch")
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        print(name,"CHECKSUM PASS")
    return cfg

def source_audit(d,mode,complete):
    x=np.loadtxt(d/"st9t_source_history.dat",ndmin=2)
    req(x.shape[1]==8 and np.isfinite(x).all(),"invalid source diagnostic")
    req(np.all(x[:,1]==mode) and np.all(x[:,2]>0) and np.all(x[:,2]==x[0,2]),"source mode/count")
    req(np.all(np.diff(x[:,0])>=0) and np.all(x[:,4:]>=0),"source diagnostic ordering")
    if complete:req(int(x[-1,0])==STEPS,"source history incomplete")
    keys=["explicit_interior_mass_norm","viscous_interior_mass_norm",
          "removed_source_mass_norm","free_volume_rhs_change_norm"]
    return {"rows":len(x),"interior_local_copies":int(x[-1,2]),
            "final_step":int(x[-1,0]),"final":dict(zip(keys,x[-1,4:].tolist())),
            "max":dict(zip(keys,np.max(x[:,4:],axis=0).tolist())),
            "scope":"preassembly source change; free volume RHS only, excludes boundary and ORTHO"}

def analyze(args):
    root=args.out;check(root);report=root/"stage9t_analysis"
    req(not report.exists(),"analysis already exists; use a new output name")
    report.mkdir()
    sp.ACTIVE_HN=5
    bf=root/"bf_reference_t0p4.npz"
    result={"BF_reference":sr.validate_bf(bf),"cases":{}}
    result["9R_BF"]=sr.compare(root/"reference_9R_t020000.npz",bf,report,"9R")
    for name,mode in NAMES.items():
        try:
            d=root/name
            r=sp.case_audit(d,8,DT,STEPS,report/name,expected_beta=.01,ranks=32)
            r["source_audit"]=source_audit(d,mode,r["completion_marker"])
            if r["completion_marker"]:
                g=r["cage_geometry"]
                req(abs(g["q_over_a"]-1.14)<1e-10 and abs(g["max_u_over_a"]-1.09852265458728)<1e-10 and g["status"]=="PASS","9R cage geometry changed")
            for k in FIELDS:
                f=report/name/f"native_t{k:06d}.npz"
                if not f.is_file():continue
                with np.load(f,allow_pickle=False) as x,np.load(root/f"reference_9R_t{k:06d}.npz",allow_pickle=False) as y:
                    req(np.allclose(x["grid"],y["grid"],atol=2e-13,rtol=1e-10),"grid mismatch")
                    r["checkpoints"][str(k)]["difference_vs_9R"]=sp.region_errors(x["grid"],x["data"],y["data"])
            f=report/name/"native_t020000.npz"
            if f.is_file():r["BF_comparison"]=sr.compare(f,bf,report,name)
            result["cases"][name]=r
        except Exception as e:
            result["cases"][name]={"error":str(e),"traceback":traceback.format_exc()}
            print(name,"AUDIT ERROR",e)
    sp.dump(report/"stage9t_audit.json",result)
    print(report/"stage9t_audit.json")

def main():
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest="mode",required=True)
    a=s.add_parser("prepare");a.add_argument("--previous",type=Path,required=True);a.add_argument("--out",type=Path,required=True);a.add_argument("--bf-npz",type=Path)
    for m in ("check","analyze","collect"):
        a=s.add_parser(m);a.add_argument("--out",type=Path,required=True)
        if m=="collect":a.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.mode=="prepare":prepare(a)
    elif a.mode=="check":check(a.out)
    elif a.mode=="analyze":analyze(a)
    else:
        a.extra_scripts=[Path(__file__),Path(sp.__file__),Path(sr.__file__),Path(sr.sq.__file__)]
        sp.collect(a)
if __name__=="__main__":main()
