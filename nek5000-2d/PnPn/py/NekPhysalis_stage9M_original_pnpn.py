#!/usr/bin/env python3
"""Stage9M: experimental original-coupling P8/P8 PLAN4 port.
No exact trace projector, IBM force, or post-solve velocity overwrite.
Requires immutable Stage9F P8_GRAD_FULL input manifest (165 files).
Three cases: free pressure, analytical inner pressure cage, cage+deep
interior pressure correction frozen. Full CFD is NOT validated locally.
"""
import argparse, hashlib, json, os, re, shutil, tarfile
from pathlib import Path

BASE_MANIFEST="d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512"
CASES={"P8_PNPN_FREE":0,"P8_PNPN_PIN":1,"P8_PNPN_PIN_CORE":2}
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v): p.write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")
def readmanifest(p):
    rows=[]
    for line in p.read_text().splitlines():
        h,s=line.split("  ",1)
        q=Path(s)
        require(not q.is_absolute() and ".." not in q.parts,"unsafe path "+s)
        rows.append((h,s))
    require(len({s for h,s in rows})==len(rows),"duplicate input")
    return rows
def verify(d):
    rows=readmanifest(d/"QH_INPUT_SHA256.txt")
    for h,s in rows:
        require((d/s).is_file() and sha(d/s)==h,"input hash mismatch: "+str(d/s))
    return rows
def once(s,a,b):
    require(s.count(a)==1,"expected one match: "+a[:100])
    return s.replace(a,b,1)
def patchfile(p,a,b):
    p.write_text(once(p.read_text(),a,b))
# Static work arrays, deliberately independent of Nek scratch commons.
F90=r"""
c-----------------------------------------------------------------------
      subroutine sm_lift_begin(pp)
c     Apply inhomogeneous analytical pressure data BEFORE the PLAN4
c     pressure residual is formed.  No post-solve field replacement.
      include 'SIZE'
      include 'TOTAL'
      integer mm
      parameter(mm=__MODE__)
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real pp(lx1,ly1,lz1,lelv)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      logical oldvc
      integer active
      common /sm_flags/ oldvc,active
      integer mi(lx2,ly2,lz2,lelv),mc(lx2,ly2,lz2,lelv)
      common /physalis_masks_p/ mi,mc
      real xp,yp,zp,up,vp,wp,ox,oy,oz,aa,rhop
      common /physalis_particle/ xp,yp,zp,up,vp,wp,
     $ ox,oy,oz,aa,rhop
      integer n,e,i,j,k,h,cnt
      real xx,yy,zz,rr,pt,ps,sw,sd,shift,sm_min,sm_max
      if (.not.ifsplit.or..not.ifaxis.or.ifstrs.or.
     $ lx2.ne.lx1.or.ly2.ne.ly1.or.param(42).ne.0.0) then
         if (nid.eq.0) write(6,*) 'SM FATAL formulation/GMRES'
         call exitt
      endif
      n=lx1*ly1*lz1*nelv
      call copy(base,pmask,n)
      call rzero(mark,n)
      call rzero(sel,n)
      call rzero(tar,n)
      oldvc=ifvcor
      active=1
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (mc(i,j,k,e).eq.1) sel(h)=1.0
         if (mm.eq.2.and.mi(i,j,k,e).eq.1) mark(h)=1.0
      enddo
      enddo
      enddo
      enddo
c     Union over shared pressure nodes. Re-evaluate Lamb at all copies.
      call dsop(sel,'MAX',lx1,ly1,lz1)
      call dsop(mark,'MAX',lx1,ly1,lz1)
      sw=0.0
      sd=0.0
      cnt=0
      sm_min=1.0d30
      sm_max=0.0
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).lt.0.5) cycle
         xx=ym1(i,j,k,e)-xp
         yy=-yp
         zz=xm1(i,j,k,e)-zp
         rr=sqrt(xx*xx+yy*yy+zz*zz)
         call s35ad_axisym8_press(xx,yy,zz,rr,aa,pt)
         call physalis_sp_pressure_frame_shift(xx,yy,zz,ps)
         tar(h)=pt+ps
         sw=sw+bm1(i,j,k,e)
         sd=sd+bm1(i,j,k,e)*(tar(h)-pp(i,j,k,e))
         cnt=cnt+1
         sm_min=min(sm_min,rr/aa)
         sm_max=max(sm_max,rr/aa)
      enddo
      enddo
      enddo
      enddo
      sw=glsum(sw,1)
      sd=glsum(sd,1)
      cnt=iglsum(cnt,1)
      sm_min=glmin(sm_min,1)
      sm_max=glmax(sm_max,1)
      if (cnt.le.0.or.sw.le.0.0.or.sm_max.ge.1.0.or.
     $ sm_min.le.0.0) then
         if (nid.eq.0) write(6,*) 'SM FATAL pressure geometry',
     $       cnt,sm_min,sm_max,sw
         call exitt
      endif
      shift=sd/sw
      if (mm.eq.0) return
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).gt.0.5) then
            if (base(h).lt.0.5) then
               write(6,*) 'SM FATAL cage/external BC overlap',nid
               call exitt
            endif
            pp(i,j,k,e)=tar(h)-shift
            mark(h)=1.0
         endif
         if (mark(h).gt.0.5) pmask(i,j,k,e)=0.0
      enddo
      enddo
      enddo
      enddo
c     An internal pressure Dirichlet set removes the constant nullspace.
c     Restore the original gauge convention AFTER solving delta p.
      ifvcor=.false.
      if (nid.eq.0.and.istep.eq.1)
     $ write(6,*) 'SM PIN geometry local copies/global extrema',
     $ mm,cnt,sm_min,sm_max
      return
      end
c-----------------------------------------------------------------------
      subroutine sm_rhs_save(r)
      include 'SIZE'
      include 'TOTAL'
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real r(nn),base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      integer n
      n=lx1*ly1*lz1*nelv
      call copy(rhs,r,n)
      call dssum(rhs,lx1,ly1,lz1)
      call col2(rhs,pmask,n)
      return
      end
c-----------------------------------------------------------------------
      subroutine sm_lift_end(dp,h1,h2)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer mm
      parameter(mm=__MODE__)
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real dp(nn),h1(nn),h2(nn)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      logical oldvc
      integer active
      common /sm_flags/ oldvc,active
      integer n,i,fu
      real rn,bn,err,tol
      n=lx1*ly1*lz1*nelv
      if (active.ne.1) call exitt
c     True assembled free-equation residual, same norm as private
c     hmh_gmres (left scaling is unity in this verified core).
      call axhelm(wk,dp,h1,h2,1,1)
      call dssum(wk,lx1,ly1,lz1)
      call col2(wk,pmask,n)
      call sub2(wk,rhs,n)
      rn=sqrt(max(0.0,glsc3(wk,wk,vmult,n)/volvm1))
      bn=sqrt(max(0.0,glsc3(rhs,rhs,vmult,n)/volvm1))
      err=0.0
      do i=1,n
         if (mark(i).gt.0.5) err=max(err,abs(dp(i)))
      enddo
      err=glmax(err,1)
      tol=max(10.0*abs(param(21)),1.0d-8*bn,1.0d-10)
      if (nid.eq.0) then
         open(newunit=fu,file='sm_pressure_history.dat',
     $    status='unknown',position='append')
         write(fu,'(2I10,1p5e24.15)') istep,mm,time,
     $    rn,bn,err,tol
         close(fu)
      endif
      if (.not.ieee_is_finite(rn).or.
     $ .not.ieee_is_finite(bn).or.
     $ .not.ieee_is_finite(err).or.rn.gt.tol.or.err.gt.1.d-9) then
         if (nid.eq.0) write(6,*) 'SM FATAL pressure residual',
     $      istep,rn,bn,err,tol
         call exitt
      endif
      call copy(pmask,base,n)
      ifvcor=oldvc
      active=0
      return
      end

c-----------------------------------------------------------------------
      subroutine sm_post_pressure
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer mm
      parameter(mm=__MODE__)
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      integer n,e,i,j,k,h,fu
      real sw,sd,mean,err,ss,share,pscale
      n=lx1*ly1*lz1*nelv
      sw=0.0
      sd=0.0
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).lt.0.5) cycle
         sw=sw+bm1(i,j,k,e)
         sd=sd+bm1(i,j,k,e)*(pr(i,j,k,e)-tar(h))
      enddo
      enddo
      enddo
      enddo
      sw=glsum(sw,1)
      sd=glsum(sd,1)
      if (sw.le.0.0) call exitt
      mean=sd/sw
      err=0.0
      ss=0.0
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (sel(h).lt.0.5) cycle
         err=max(err,abs(pr(i,j,k,e)-tar(h)-mean))
         ss=ss+bm1(i,j,k,e)*(pr(i,j,k,e)-tar(h)-mean)**2
      enddo
      enddo
      enddo
      enddo
      err=glmax(err,1)
      ss=sqrt(max(0.0,glsum(ss,1)/sw))
c     Continuous pressure must agree at all shared copies. Audit
c     at startup and sparse milestones, not on every iteration.
      share=-1.0
      if (istep.le.3.or.mod(istep,1000).eq.0) then
         call copy(wk,pr,n)
         call copy(rhs,pr,n)
         call dsop(wk,'MAX',lx1,ly1,lz1)
         call dsop(rhs,'MIN',lx1,ly1,lz1)
         call sub2(wk,rhs,n)
         share=glamax(wk,n)
      endif
      pscale=max(1.0,glamax(pr,n))
      if (nid.eq.0) then
         open(newunit=fu,file='sm_pressure_cage_history.dat',
     $    status='unknown',position='append')
         write(fu,'(2I10,1p5e24.15)') istep,mm,time,
     $    ss,err,mean,share
         close(fu)
      endif
      if (.not.ieee_is_finite(err).or.
     $ .not.ieee_is_finite(ss).or.
     $ .not.ieee_is_finite(share).or.
     $ (mm.ne.0.and.err.gt.1.d-8*pscale).or.
     $ share.gt.1.d-8*pscale) then
         if (nid.eq.0) write(6,*) 'SM FATAL pressure cage/share',
     $     istep,err,share,pscale
         call exitt
      endif
      return
      end
c-----------------------------------------------------------------------
      subroutine sm_velocity_check
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer mi(lx1,ly1,lz1,lelv),mc(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mi,mc
      real ub(lx1,ly1,lz1,lelv),vb(lx1,ly1,lz1,lelv)
      real wb(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ ub,vb,wb
      integer e,i,j,k,fu
      real err,emax
      err=0.0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         if (mi(i,j,k,e).eq.1.or.mc(i,j,k,e).eq.1) then
            err=max(err,abs(vx(i,j,k,e)-ub(i,j,k,e)),
     $                  abs(vy(i,j,k,e)-vb(i,j,k,e)))
         endif
      enddo
      enddo
      enddo
      enddo
      emax=glmax(err,1)
      if (nid.eq.0) then
         open(newunit=fu,file='sm_velocity_history.dat',
     $    status='unknown',position='append')
         write(fu,'(I10,1p2e24.15)') istep,time,emax
         close(fu)
      endif
      if (.not.ieee_is_finite(emax).or.emax.gt.1.d-8) then
         if (nid.eq.0) write(6,*) 'SM FATAL velocity cage',
     $      istep,emax
         call exitt
      endif
      return
      end
"""
def prepare(args):
    src=args.previous/"P8_GRAD_FULL"
    require(sha(src/"QH_INPUT_SHA256.txt")==BASE_MANIFEST,"not exact 9F P8 input manifest")
    rows=verify(src)
    require(len(rows)==165,"unexpected number of inputs")
    require(not args.out.exists(),"out exists; never overwrite")
    args.out.mkdir(parents=True)
    configs={}
    for name,mode in CASES.items():
        d=args.out/name
        d.mkdir()
        for h,s in rows:
            target=d/s;target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/s,target)
        patchfile(d/"SIZE","parameter (lx2=lx1-2)","parameter (lx2=lx1)")
        usr=(d/"set.usr").read_text()
        usr=once(usr,"if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.\n     $    lx2.ne.lx1-2.or.lx1.ne.9) then",
                     "if (ldim.ne.2.or..not.ifaxis.or..not.ifsplit.or.\n     $    lx2.ne.lx1.or.lx1.ne.9) then")
        usr=once(usr,"if (lx1.ne.9.or.ly1.ne.9.or.lx2.ne.7\n     $ .or.ly2.ne.7.or..not.ifaxis.or.ifsplit.or.ifstrs)",
                     "if (lx1.ne.9.or.ly1.ne.9.or.lx2.ne.9\n     $ .or.ly2.ne.9.or..not.ifaxis.or..not.ifsplit.or.ifstrs)")
        usr=once(usr,"if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.\n     $ lx1.ne.9.or.lx2.ne.7.or.lz1.ne.1) call exitt",
                     "if (ldim.ne.2.or..not.ifaxis.or..not.ifsplit.or.\n     $ lx1.ne.9.or.lx2.ne.9.or.lz1.ne.1) call exitt")
        # Match legacy metadata/initialization checks to actual PLAN4 mode.
        usr=once(usr,"stage23_interior_on = 1",f"stage23_interior_on = {int(mode==2)}")
        usr=once(usr,"stage23_lift_on = 1",f"stage23_lift_on = {int(mode!=0)}")
        usr=once(usr,"if (stage23_interior_on.ne.1) then",
                     f"if (stage23_interior_on.ne.{int(mode==2)}) then")
        usr=once(usr,"if (stage23_lift_on.ne.1) then",
                     f"if (stage23_lift_on.ne.{int(mode!=0)}) then")
        usr=once(usr,"stage23_interior_on.ne.1 .or.\n     $    stage23_lift_on.ne.1) then",
                     f"stage23_interior_on.ne.{int(mode==2)} .or.\\n     $    stage23_lift_on.ne.{int(mode!=0)}) then".replace("\\n","\n"))
        usr=once(usr,"'FATAL STAGE24: interior treatment inactive'",
                     "'SM FATAL interior treatment mode'")
        usr=once(usr,"'FATAL STAGE24: pressure-cage lift inactive'",
                     "'SM FATAL pressure cage mode'")
        usr=once(usr,"if (abs(param(42)-1.0).gt.1.0e-12) then",
                     "if (abs(param(42)).gt.1.0e-12) then")
        usr=once(usr,"'FATAL STAGE31: expected PCG P042=1, got '",
                     "'SM FATAL expected GMRES P042=0, got '")
        usr=once(usr,"'STAGE31 PCG production P042/tol='",
                     "'SM PLAN4 GMRES P042/tol='")
        usr=once(usr,"'STAGE35A LOCALCART PCG MAXIT=10000'",
                     "'SM standard PLAN4 pressure solve'")
        usr=once(usr,"'STAGE31 SPATIAL RESUME: PHYSICS UNCHANGED'",
                     "'SM experimental PNPN; no trace projector'")
        usr=once(usr,"'STAGE27 MEAN-FREE PRESSURE CORE: ACTIVE'",
                     "'SM legacy controls checked; PLAN4 active'")
        usr=once(usr,"      sf_global=iglsum(sf_bad,1)",
                  "      if (maxval(abs(s35pr8(1:3))).gt.1.d6) sf_bad=1\n"
                  "      if (maxval(abs(s35fr8(1:3))).gt.1.d6) sf_bad=1\n"
                  "      if (maxval(abs(s35p8(1:3))).gt.1.d4) sf_bad=1\n"
                  "      if (maxval(abs(s35f8(1:3))).gt.1.d4) sf_bad=1\n"
                  "      sf_global=iglsum(sf_bad,1)")
        # Retain legacy divergence record for compatibility only; it is NOT
        # a physical divergence norm. Wall and exterior sample diagnostics
        # below use actual velocity and its physical derivatives.
        usr += "\n"+F90.replace("__MODE__",str(mode))
        (d/"set.usr").write_text(usr)
        c=d/"ACTIVE_CORE_BK/core"
        drive=(c/"drive2.f").read_text()
        old=next(l for l in drive.splitlines() if re.match(r"^\s*call plan4 \(igeom\)",l,re.I))
        drive=once(drive,old,"         call physalis_pre_plan3_hook(igeom)\n"+old+
                   "\n         call physalis_post_plan3_hook(igeom)")
        (c/"drive2.f").write_text(drive)
        plan=(c/"plan4.f").read_text()
        plan=once(plan,"         call crespsp  (respr)","         call es_audit('P4_BEFORE_P',vx,vy)\n         call crespsp  (respr)\n         call sm_rhs_save(respr)")
        plan=once(plan,"         call add2    (pr,dpr,ntot1)","         call sm_lift_end(dpr,h1,h2)\n         call add2    (pr,dpr,ntot1)")
        plan=once(plan,"      call bcdirpr (pr)","      call bcdirpr (pr)\n      call sm_lift_begin(pr)")
        plan=once(plan,"         call ortho   (pr)","         call ortho   (pr)\n         call sm_post_pressure")
        plan=once(plan,"         call opadd2       (vx,vy,vz,dv1,dv2,dv3)","         call opadd2       (vx,vy,vz,dv1,dv2,dv3)\n         call sm_velocity_check\n         call es_audit('P4_AFTER_U',vx,vy)\n         call physalis_restore_cage_mask(v1mask,v2mask,v3mask)")
        (c/"plan4.f").write_text(plan)
        gm=(c/"gmres.f").read_text()
        # There are multiple GMRES routines: patch only the equal-order one.
        start=gm.index("      subroutine hmh_gmres(")
        stop=gm.index("      subroutine set_overlap2",start)
        sub=gm[start:stop]
        old="            call ortho        (z_gmres(1,j)) ! Orthogonalize wrt null space, if present"
        sub=once(sub,old,old+"\n            call col2(z_gmres(1,j),pmask,n)")
        gm=gm[:start]+sub+gm[stop:]
        (c/"gmres.f").write_text(gm)
        sl=(d/"set.slurm").read_text()
        sl=once(sl,"#SBATCH --job-name=SN9F_P8","#SBATCH --job-name=SN9M_"+name.removeprefix("P8_PNPN_"))
        sl=once(sl,"echo \"QI original Physalis cold-start, steps=40000, ranks=16\"",
                   "echo \"SM PNPN PLAN4 experimental cold-start, mode="+str(mode)+", ranks=16\"")
        sl=once(sl,"test -s es_surface_history.dat || fail \"missing live wall/PCORR diagnostics\"",
                   "test -s es_surface_history.dat || fail \"missing live wall diagnostics\"\n"
                   "test -s sm_pressure_history.dat || fail \"missing true pressure residual\"\n"
                   "test -s sm_pressure_cage_history.dat || fail \"missing applied pressure cage check\"\n"
                   "test -s sm_velocity_history.dat || fail \"missing applied cage check\"")
        (d/"set.slurm").write_text(sl)
        cfg=json.loads((d/"sf_config.json").read_text())
        cfg.update(formulation="PNPN",pressure_order=8,stage9m_mode=mode,
                   pressure_treatment=["free","inner_cage","inner_cage_and_frozen_interior"][mode],
                   source_case="9F P8_GRAD_FULL",exact_trace_constraint=False,
                   status="experimental_unvalidated_MPI")
        dump(d/"sf_config.json",cfg)
        (d/"QH_READY").write_text("Stage9M experimental PNPN; no exact trace constraint\n")
        (d/"QH_INPUT_SHA256.txt").write_text("".join(sha(d/s)+"  "+s+"\n" for h,s in rows))
        configs[name]=cfg
    dump(args.out/"QH_PAIR.json",configs)
    # Save reference common-coordinate velocity fields for independent comparison.
    for step in (20000,40000):
        files=sorted(src.glob(f"stage37_samples_r*_t{step:06d}.dat"))
        require(len(files)==16,"missing 9F common coordinate records")
        import numpy as np
        a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>200])
        a=a[np.argsort(a[:,0])]
        require(a.shape[1]==13 and np.all(np.isfinite(a)) and len(np.unique(a[:,0]))==len(a),"bad reference samples")
        require(np.count_nonzero(np.hypot(a[:,3],a[:,4])>=1.3)==4634,"reference exterior point count changed")
        np.savetxt(args.out/f"sm_reference_t{step:06d}.dat",a,fmt="%.17e")
    (args.out/"SM_REFERENCE_SHA256.txt").write_text("".join(
        sha(args.out/f"sm_reference_t{step:06d}.dat")+"  "+f"sm_reference_t{step:06d}.dat"+"\n"
        for step in (20000,40000)))
    (args.out/"QH_PAIR_READY").write_text(sha(args.out/"QH_PAIR.json")+"\n")
    check(args.out)
def check(root):
    require(sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    for h,s in readmanifest(root/"SM_REFERENCE_SHA256.txt"):
        require(sha(root/s)==h,"reference sample checksum")
    configs=json.loads((root/"QH_PAIR.json").read_text())
    require(set(configs)==set(CASES),"wrong cases")
    for name in CASES:
        verify(root/name)
        print(name,"CHECKSUM PASS")
    return configs
A=0.005
NU=1e-4
def lamb(z,r,c,pressure=False):
    """Direct translation of verified s35ad_axisym8_vel/press.
       z,r dimensionless by a. Never evaluate singular solution at center."""
    import numpy as np
    from numpy.polynomial.legendre import Legendre
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    s=np.hypot(z,r)
    require(np.all(s>1e-12),"singular Lamb evaluation")
    mu=z/s; st=r/s
    ur=np.zeros_like(s); ut=ur.copy(); pr=ur.copy()
    for n,(P,F) in enumerate(np.asarray(c).reshape(3,2),1):
        L=Legendre.basis(n)
        norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(mu); dY=-norm*st*L.deriv()(mu)
        a1=n*(n+3)/(2*(2*n+3))*s**(n+1)
        a2=.25*n*(n-2)*s**(-n)
        a3=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        b1=n*(n+1)*s**(n-1)
        b2=.5*n*(n-2)*(2*n+1)*s**(-n)
        b3=-.5*n*n*(2*n-1)*s**(-n-2)
        ar=a1/(n+3)-a3/n-.25*n*s**(-n)
        br=b1/(n+1)-b3/n-.5*n*(2*n+1)*s**(-n)
        at=(a1+a2+a3)/(n*(n+1))
        bt=(b1+b2+b3)/(n*(n+1))
        ur+=NU/A*(ar*P+br*F)*Y
        ut+=NU/A*(at*P+bt*F)*dY
        pr+=NU**2/A**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P
                    -n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    out=np.stack((ur*mu-ut*st,ur*st+ut*mu),axis=-1)
    return np.concatenate((out,pr[...,None]),axis=-1) if pressure else out

def drag(c):
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    q,w=leggauss(128); r=np.sqrt(1-q*q)
    p=lamb(q,r,c,True)[:,2]
    p-=np.average(p,weights=w)
    h=5e-5
    grad=sum(k*lamb(q*(1+i*h),r*(1+i*h),c)
        for i,k in enumerate([-25,48,-36,16,-3]))/(12*h*A)
    tau=NU*(-r*grad[:,0]+q*grad[:,1])
    normal=2*NU*(q*grad[:,0]+r*grad[:,1])
    cp=float(4*np.dot(w,-p*q)); cv=float(4*np.dot(w,normal*q-tau*r))
    return {"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}


def analyze(root):
    import numpy as np
    cfg=check(root); result={}
    for name,mode in CASES.items():
        d=root/name; r={"mode":mode,"completed":(d/"QH_COMPLETE").is_file()}
        try:
            f=d/"es_surface_history.dat"
            rows=[l.split() for l in f.read_text().splitlines() if l.startswith("FINAL ")] if f.exists() else []
            if rows:
                x=rows[-1];r.update(step=int(x[1]),time=float(x[2]),Un_rms=float(x[3]),Ut_rms=float(x[4]),Un_max=float(x[5]),Ut_max=float(x[6]),mean_Un=float(x[7]))
                r["surface_vector_rms"]=(r["Un_rms"]**2+r["Ut_rms"]**2)**.5
            for k,fname in [("pressure","sm_pressure_history.dat"),("pressure_cage","sm_pressure_cage_history.dat"),("velocity","sm_velocity_history.dat")]:
                f=d/fname
                if f.exists():
                    a=np.loadtxt(f,ndmin=2)
                    r[k+"_last"]=a[-1].tolist()
                    r[k+"_max_abs_cols"]=np.max(abs(a),axis=0).tolist()
            for step in (20000,40000):
                files=sorted(d.glob(f"es_native_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>150])
                    a=a[np.argsort(a[:,1])];w=a[:,3]/2
                    require(len(a)==131 and np.isclose(w.sum(),1),"wall quadrature")
                    dp=a[:,8]-a[:,9];dp-=np.dot(w,dp)
                    mu=a[:,2]; st=np.sqrt(np.maximum(0,1-mu*mu))
                    pwall=a[:,8]-np.dot(w,a[:,8])
                    cp=float(8*np.dot(w,-pwall*mu))
                    cv=float(8*np.dot(w,(a[:,11]+a[:,8])*mu-a[:,10]*st))
                    r[f"wall_{step}"]={"div_rms":float(np.sqrt(w@(a[:,12]**2))),
                        "pressure_mismatch_rms":float(np.sqrt(w@(dp**2))),
                        "shear_rms":float(np.sqrt(w@(a[:,10]**2))),
                        "SEM_surface_stress_diagnostic":{"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}}
                files=sorted(d.glob(f"stage37_samples_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>200])
                    a=a[np.argsort(a[:,0])]
                    b=np.loadtxt(root/f"sm_reference_t{step:06d}.dat",ndmin=2)
                    require(a.shape==b.shape and np.max(abs(a[:,:5]-b[:,:5]))<1e-8,"reference coordinates mismatch")
                    # stage37 format gid step time z/a R/a Uz Ur ...
                    mask=np.hypot(a[:,3],a[:,4])>=1.3
                    w=a[mask,4];du=a[mask,5:7]-b[mask,5:7]
                    rms=np.sqrt(np.sum(w[:,None]*du**2,axis=0)/w.sum())
                    div=a[mask,8]+a[mask,11]+a[mask,6]/(A*a[mask,4])
                    db=b[mask,8]+b[mask,11]+b[mask,6]/(A*b[mask,4])
                    r[f"exterior_difference_vs_9F_{step}"]={"count":int(mask.sum()),
                        "axial_rms":float(rms[0]),"radial_rms":float(rms[1]),
                        "vector_rms":float(np.linalg.norm(rms)),
                        "candidate_div_rms":float(np.sqrt(np.dot(w,div**2)/w.sum())),
                        "reference_9F_div_rms":float(np.sqrt(np.dot(w,db**2)/w.sum())),
                        "scope":"sample grid, not exact volume quadrature; 9F is not BF"}
            # Actual committed active Lamb coefficients; force formula
            # follows Stage9F's axisymmetric mode-1 convention.
            f=d/"ne_coeff_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                r["coefficient_last_rows"]=a[-3:].tolist()
                for step in (20000,40000):
                    c=a[a[:,0]==step]
                    if c.shape==(3,8) and np.array_equal(c[:,1],[1,2,3]):
                        cd=drag(c[:,6:8])
                        r[f"Lamb_drag_{step}"]=cd
                        if step==20000:
                            bf={"Cd_pressure":0.5119577047717532,
                                "Cd_viscous":0.5766151366409902,
                                "Cd":1.0885728414127434}
                            r["BF_P24_t0p4_Cd_reference"]=bf
                            r["BF_Cd_relative_errors_t0p4"]={k:(cd[k]-v)/v for k,v in bf.items()}
            if rows:
                r["no_slip_screen"]=bool(r["Un_rms"]<=1e-4 and r["Ut_rms"]<=1e-4
                                         and r["Un_max"]<=1e-3 and r["Ut_max"]<=1e-3)
            f=d/"stage37_convergence_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                if a.shape[1]==13:
                    r["CFL_max"]=float(np.max(a[:,10]))
            f=d/"qh_runtime.log"
            if f.exists():
                r["last_runtime_lines"]=f.read_text(errors="replace").splitlines()[-30:]
        except Exception as e: r["analysis_error"]=str(e)
        r["physical_improvement_proven"]=False
        result[name]=r
        print(name,r.get("step"),r.get("surface_vector_rms"),r.get("analysis_error",""))
    dump(root/"sm_audit.json",result)
def collect(root,archive):
    check(root);require(not archive.exists(),"archive exists")
    with tarfile.open(archive,"w:gz",compresslevel=3) as t:
        t.add(Path(__file__),arcname=Path(__file__).name)
        for f in root.iterdir():
            if f.is_file(): t.add(f,arcname=str(Path(root.name)/f.name))
        for name in CASES:
            d=root/name
            for f in d.iterdir():
                if f.is_file() and (f.name.startswith(("sm_","sf_","sp_","sn_","es_","ne_","stage37_","stage38_","stage39_","stage35AD_","stage23_","stage27_","stage33c_","stage19_","stage24_","qh_","slurm_","QH_","set0.f")) or f.name in ("SIZE","STAGE12","set.usr","set.par","set.slurm")):
                    t.add(f,arcname=str(Path(root.name)/name/f.name))
            for f in ("drive2.f","plan4.f","gmres.f"):
                t.add(d/"ACTIVE_CORE_BK/core"/f,arcname=str(Path(root.name)/name/"ACTIVE_CORE_BK/core"/f))
    print(archive,archive.stat().st_size)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest="action",required=True)
    q=s.add_parser("prepare");q.add_argument("--previous",type=Path,required=True);q.add_argument("--out",type=Path,required=True)
    for act in ("check","analyze","collect"):
        q=s.add_parser(act);q.add_argument("--out",type=Path,required=True)
        if act=="collect":q.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":analyze(a.out)
    else:collect(a.out,a.archive)
if __name__=="__main__":main()
