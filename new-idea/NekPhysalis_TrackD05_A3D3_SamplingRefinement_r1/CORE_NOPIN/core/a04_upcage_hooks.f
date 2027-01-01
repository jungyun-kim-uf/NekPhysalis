c     A04 selected-cage geometry guard for fixed axisymmetric sphere.
      subroutine a04_upcage_geometry
      use, intrinsic :: ieee_arithmetic
      include 'SIZE'
      include 'TOTAL'
      integer core_d_case_id
      integer niu,ncu,nip,ncp,mode,pfilter,us,ps,ul,pl,uc,pc
      real hmin,hmean,pmin,pmean,du,dp,umin,umax,pminr,pmaxr
      real ur,prr,divn,q,beta,tolc,tolu,thicku,thickp
      integer a4pmode,a4niter,a4lmax,a4ppmode
      common /physalis_diag/ hmin,hmean,pmin,pmean,du,dp,
     $ umin,umax,pminr,pmaxr,ur,prr,divn,niu,ncu,nip,ncp
      common /stage9_cage_i/ mode,pfilter
      common /physalis_params/ a4pmode,a4niter,a4lmax,a4ppmode,
     $ beta,tolc,tolu,
     $ q,thicku,thickp
      logical done
      save done
      data done /.false./
      integer bad,warn
      if (done) return
      call stage35bq_decode_cage(mode,us,ps,ul,pl,uc,pc)
      bad=0
      warn=0
      if (core_d_case_id().eq.3) us=0
c     Pressure cage intentionally absent (all GL rows retained).
      ps=0
      pl=0
      pc=0
      if (ldim.ne.2.or.ncu.le.0.or.ncp.ne.0) bad=1
      if (.not.ieee_is_finite(umin).or.
     $    .not.ieee_is_finite(umax).or.
     $    .not.ieee_is_finite(pminr).or.
     $    .not.ieee_is_finite(pmaxr)) bad=1
c     Fail rather than substitute a rigid value at the singular center.
      if (umin.le.1.e-10) bad=1
      if (pminr.ne.0.0.or.pmaxr.ne.0.0) bad=1
      if (us.eq.1.and.umin.lt.1.-1.e-10) bad=1
      if (us.eq.-1.and.umax.gt.1.+1.e-10) bad=1
      if (ps.eq.1.and.pminr.lt.1.-1.e-10) bad=1
      if (ps.eq.-1.and.pmaxr.gt.1.+1.e-10) bad=1
      if (us.eq.0.and.
     $    (umin.ge.1.0.or.umax.lt.1.0)) bad=1
      if (us.ne.-1.and.umax.ge.q) warn=1
      if (ps.eq.1.and.pmaxr.ge.q) warn=1
      if (nid.eq.0) then
         open(97,file='a04_upcage_geometry.dat',status='replace')
         write(97,'(A)') '# mode us ps ul pl uc pc nU nP '//
     $       'minU maxU minP maxP q warning bad'
         write(97,'(9I8,5(1X,ES23.15),2I5)') mode,us,ps,ul,pl,
     $       uc,pc,ncu,ncp,umin,umax,pminr,pmaxr,q,warn,bad
         close(97)
         if (warn.ne.0) write(6,*) 'A04 cage reaches/passes q'
         if (bad.ne.0) write(6,*) 'A04 invalid selected cage'
      endif
      if (bad.ne.0) call exitt
      done=.true.
      return
      end
c-----------------------------------------------------------------------
      subroutine a04_cage_audit(a4phase)
      use, intrinsic :: ieee_arithmetic
      include 'SIZE'
      include 'TOTAL'
      integer a4phase,a4i,a4j,a4k,a4e,a4ni,a4no,a4np,a4nb
      integer a4mi(lx1,ly1,lz1,lelv),a4mc(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ a4mi,a4mc
      integer a4mp(lx2,ly2,lz2,lelv),a4pc(lx2,ly2,lz2,lelv)
      common /physalis_masks_p/ a4mp,a4pc
      real a4ub(lx1,ly1,lz1,lelv),a4vb(lx1,ly1,lz1,lelv)
      real a4wb(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ a4ub,a4vb,a4wb
      real a4pb(lx2,ly2,lz2,lelv)
      common /physalis_bc_p/ a4pb
      real a4px,a4py,a4pz,a4pu,a4pv,a4pw,a4ox,a4oy,a4oz,a4pa,a4prho
      common /physalis_particle/ a4px,a4py,a4pz,a4pu,a4pv,a4pw,a4ox,
     $ a4oy,a4oz,
     $ a4pa,a4prho
      real a4x,a4y,a4z,a4rr,a4nu,a4ux,a4uy,a4uz,a4p,a4shift,a4te,a4err,
     $ a4d,a4pm
      real a4it,a4ot,a4ie,a4oe,a4im,a4om,a4pt,a4ps,a4pwgt,a4psq,a4prms
      real a4g(13)
      integer a4lastpre,a4lastpost
      save a4lastpre,a4lastpost
      data a4lastpre,a4lastpost /-1,-1/
      if (istep.le.0) return
      if (istep.gt.10.and.mod(istep,1000).ne.0.and.
     $    lastep.ne.1) return
      if (a4phase.eq.0) then
         if (a4lastpre.eq.istep) return
         a4lastpre=istep
      else
         if (a4lastpost.eq.istep) return
         a4lastpost=istep
      endif
      a4ni=0
      a4no=0
      a4np=0
      a4nb=0
      a4it=0.0
      a4ot=0.0
      a4ie=0.0
      a4oe=0.0
      a4im=0.0
      a4om=0.0
      a4pt=0.0
      a4ps=0.0
      a4pwgt=0.0
      a4psq=0.0
      a4nu=abs(param(2))/max(abs(param(1)),1.0e-30)
      do a4e=1,nelv
      do a4k=1,lz1
      do a4j=1,ly1
      do a4i=1,lx1
         if (a4mc(a4i,a4j,a4k,a4e).ne.1) cycle
         a4x=ym1(a4i,a4j,a4k,a4e)-a4px
         a4y=-a4py
         a4z=xm1(a4i,a4j,a4k,a4e)-a4pz
         a4rr=sqrt(a4x*a4x+a4y*a4y+a4z*a4z)
         if (a4rr.le.1.0e-10*a4pa) then
            a4nb=a4nb+1
            cycle
         endif
         call s35ad_axisym8_vel(a4x,a4y,a4z,a4rr,a4pa,a4nu,a4ux,a4uy,
     $ a4uz)
         a4uz=a4uz+a4pw+a4ox*a4y-a4oy*a4x
         a4ux=a4ux+a4pu+a4oy*a4z-a4oz*a4y
         if (abs(ym1(a4i,a4j,a4k,a4e)).le.1.0e-10*a4pa) a4ux=0.0
         a4te=sqrt((a4ub(a4i,a4j,a4k,a4e)-a4uz)**2+(a4vb(a4i,a4j,a4k,
     $ a4e)-a4ux)**2)
         a4err=sqrt((vx(a4i,a4j,a4k,a4e)-a4ub(a4i,a4j,a4k,a4e))**2+
     $            (vy(a4i,a4j,a4k,a4e)-a4vb(a4i,a4j,a4k,a4e))**2)
         a4d=sqrt(a4ub(a4i,a4j,a4k,a4e)**2+a4vb(a4i,a4j,a4k,a4e)**2)
         if (.not.ieee_is_finite(a4te).or.
     $       .not.ieee_is_finite(a4err).or.
     $       .not.ieee_is_finite(a4d)) a4nb=a4nb+1
         if (a4mi(a4i,a4j,a4k,a4e).eq.1) then
            a4ni=a4ni+1
            a4it=max(a4it,a4te)
            a4ie=max(a4ie,a4err)
            a4im=max(a4im,a4d)
         else
            a4no=a4no+1
            a4ot=max(a4ot,a4te)
            a4oe=max(a4oe,a4err)
            a4om=max(a4om,a4d)
         endif
      enddo
      enddo
      enddo
      enddo
      do a4e=1,nelv
      do a4k=1,lz2
      do a4j=1,ly2
      do a4i=1,lx2
         if (a4pc(a4i,a4j,a4k,a4e).ne.1) cycle
         a4x=ym2(a4i,a4j,a4k,a4e)-a4px
         a4y=-a4py
         a4z=xm2(a4i,a4j,a4k,a4e)-a4pz
         a4rr=sqrt(a4x*a4x+a4y*a4y+a4z*a4z)
         if (a4rr.le.1.0e-10*a4pa) then
            a4nb=a4nb+1
            cycle
         endif
         call s35ad_axisym8_press(a4x,a4y,a4z,a4rr,a4pa,a4p)
         call physalis_sp_pressure_frame_shift(a4x,a4y,a4z,a4shift)
         a4pt=max(a4pt,abs(a4pb(a4i,a4j,a4k,a4e)-a4p-a4shift))
         a4d=pr(a4i,a4j,a4k,a4e)-a4pb(a4i,a4j,a4k,a4e)
         if (.not.ieee_is_finite(a4p).or.
     $       .not.ieee_is_finite(a4shift).or.
     $       .not.ieee_is_finite(a4d)) a4nb=a4nb+1
         a4ps=a4ps+bm2(a4i,a4j,a4k,a4e)*a4d
         a4pwgt=a4pwgt+bm2(a4i,a4j,a4k,a4e)
         a4np=a4np+1
      enddo
      enddo
      enddo
      enddo
      a4nb=iglsum(a4nb,1)
      if (a4nb.ne.0) call exitt
      a4ni=iglsum(a4ni,1)
      a4no=iglsum(a4no,1)
      a4np=iglsum(a4np,1)
      a4ps=glsum(a4ps,1)
      a4pwgt=glsum(a4pwgt,1)
      if (a4ni+a4no.le.0.or.a4np.ne.0.or.a4pwgt.ne.0.0)
     $ call exitt
c     P metrics are not applicable; keep zero sentinels in old format.
      a4pm=0.0
      do a4e=1,nelv
      do a4k=1,lz2
      do a4j=1,ly2
      do a4i=1,lx2
         if (a4pc(a4i,a4j,a4k,a4e).ne.1) cycle
         a4d=pr(a4i,a4j,a4k,a4e)-a4pb(a4i,a4j,a4k,a4e)-a4pm
         a4psq=a4psq+bm2(a4i,a4j,a4k,a4e)*a4d*a4d
      enddo
      enddo
      enddo
      enddo
      a4psq=glsum(a4psq,1)
      a4prms=0.0
      a4g(1)=glmax(a4it,1)
      a4g(2)=glmax(a4ot,1)
      a4g(3)=glmax(a4pt,1)
      a4g(4)=glmax(a4ie,1)
      a4g(5)=glmax(a4oe,1)
      a4g(6)=a4prms
      a4g(7)=a4pm
      a4g(8)=glmax(a4im,1)
      a4g(9)=glmax(a4om,1)
      if (nid.eq.0) then
         open(97,file='a04_cage_audit.dat',status='unknown',
     $        position='append')
         write(97,'(I10,1X,I2,1X,ES23.15,3(1X,I10),9(1X,ES23.15))')
     $        istep,a4phase,time,a4ni,a4no,a4np,(a4g(a4i),a4i=1,9)
         close(97)
      endif
      return
      end

