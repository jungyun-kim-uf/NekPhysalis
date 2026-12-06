c-----------------------------------------------------------------------
c     Frozen-response diagnostic: same free PPE RHS and BDF2 momentum
c     source, altered pressure targets only. Not a restart or time step.
      subroutine sz_frozen
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer szn
      parameter(szn=lx1*ly1*lz1*lelv)
      real szbase(szn),szmark(szn),szsel(szn),sztar(szn)
      real szrhs0(szn),szwk0(szn)
      common /sm_work/ szbase,szmark,szsel,sztar,szrhs0,szwk0
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      real xp,yp,zp,up,vp,wp,ox,oy,oz,aa,rhop
      common /physalis_particle/ xp,yp,zp,up,vp,wp,
     $ ox,oy,oz,aa,rhop
      real szold(szn),sznew(szn),szlift(szn),szdp(szn)
      real szrhs(szn),szh1(szn),szh2(szn),sztmp(szn)
      real szgz(szn),szgr(szn),szg3(szn),szuz(szn),szur(szn)
      save szold,sznew,szlift,szdp,szrhs,szh1,szh2,sztmp
      save szgz,szgr,szg3,szuz,szur
      integer szmi(lx1,ly1,lz1,lelv),szmc(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ szmi,szmc
      real szco(10),szs0,szsc,szshift,szsw,szsd
      real szxx,szyy,szzz,szrr,szpo,szpn
      real szrn,szbn,szfix,szshare,szuzerr,szurerr
      real szuznorm,szurnorm,szp21,szp22,szbd,szcnt
      real szunfix,szpmax,szumax,szreg,sztolps,szrestol
      integer szmode,szstep,szkind,sznloc,sze,szi,szj,szh
      integer szio,szg,szcount,sznf,szouter
      character*80 szname
      if (.not.ifaxis.or..not.ifsplit.or.ifstrs.or.if3d
     $ .or.lx1.ne.9.or.lx2.ne.9.or.lz1.ne.1
     $ .or.ifield.ne.1.or.param(42).ne.0.0
     $ .or.abs(dt-2.d-5).gt.1.d-12) call exitt
      sznloc=lx1*ly1*lz1*nelv
      szcount=0
      do sze=1,nelv
      do szj=1,ly1
      do szi=1,lx1
         if (szmi(szi,szj,1,sze).ne.1.and.
     $       szmc(szi,szj,1,sze).ne.1) cycle
         if (v1mask(szi,szj,1,sze).gt.0.5.or.
     $       v2mask(szi,szj,1,sze).gt.0.5)
     $       szcount=szcount+1
      enddo
      enddo
      enddo
      if (iglsum(szcount,1).ne.0) then
         if (nid.eq.0) write(6,*) 'SZ VELOCITY MASK FAIL'
         call exitt
      endif
c     Use the actual production pressure mask and gauge-selection rows.
c     This is an isolated diagnostic job, which exits before stepping.
      call bcdirpr(pr)
      call sm_lift_begin(pr)
      szs0=1.d30
      szcnt=0.
      szouter=0
      szh=0
      do sze=1,nelv
      do szj=1,ly1
      do szi=1,lx1
         szh=szh+1
         if (szbase(szh).lt.0.5) szouter=szouter+1
         if (szmark(szh).gt.0.5) szcnt=szcnt+1.
         if (szsel(szh).lt.0.5) cycle
         szxx=ym1(szi,szj,1,sze)-xp
         szyy=-yp
         szzz=xm1(szi,szj,1,sze)-zp
         szs0=min(szs0,sqrt(szxx**2+szyy**2+szzz**2)/aa)
      enddo
      enddo
      enddo
      szs0=glmin(szs0,1)
      szcnt=glsum(szcnt,1)
      szouter=iglsum(szouter,1)
      if (abs(szs0-0.9112782188918d0).gt.1.d-9.or.
     $    szcnt.ne.104.) then
         if (nid.eq.0) write(6,*) 'SZ MASK/S0',szcnt,szs0
         call exitt
      endif
      szp21=param(21)
      szp22=param(22)
      szbd=bd(1)
      sztolps=tolps
      szrestol=restol(ifield)
      param(21)=1.d-10
      param(22)=1.d-10
      tolps=1.d-10
      restol(ifield)=1.d-10
      open(unit=88,file='sz_coefficients.dat',status='old')
      read(88,*) sznf
      if (sznf.ne.4) call exitt
      write(szname,'(a,i6.6,a)') 'sz_frozen_rank',nid,'.dat'
      open(unit=87,file=szname,status='new',iostat=szio)
      if (szio.ne.0) call exitt
      if (nid.eq.0) open(unit=86,file='sz_frozen_history.dat',
     $                    status='new')
      do szmode=1,4
         read(88,*) szstep,szkind,szco
         if ((szstep.ne.20000.and.szstep.ne.40000).or.
     $       (szkind.ne.1.and.szkind.ne.2)) call exitt
         do szi=1,5
            s35p8(szi)=szco(2*szi-1)
            s35f8(szi)=szco(2*szi)
         enddo
         szsc=szs0
         if (szkind.eq.2) szsc=1.0
         call rzero(szold,sznloc)
         call rzero(sznew,sznloc)
         call rzero(szlift,sznloc)
         szsw=0.
         szsd=0.
         szh=0
         do sze=1,nelv
         do szj=1,ly1
         do szi=1,lx1
            szh=szh+1
            if (szmark(szh).lt.0.5) cycle
            szxx=ym1(szi,szj,1,sze)-xp
            szyy=-yp
            szzz=xm1(szi,szj,1,sze)-zp
            szrr=sqrt(szxx**2+szyy**2+szzz**2)
            if (szsel(szh).gt.0.5) then
               call s35ad_axisym8_press(szxx,szyy,szzz,
     $               szrr,aa,szpo)
            else
               call sn9n_core_pressure(szxx,szyy,szzz,
     $               szrr,aa,szs0,szpo)
            endif
            call sz_c2_pressure(szxx,szyy,szzz,
     $            szrr,aa,szsc,szpn)
c           Preserve original cage values exactly for core-only C2.
            if (szkind.eq.1.and.szsel(szh).gt.0.5) szpn=szpo
            szold(szh)=szpo
            sznew(szh)=szpn
            if (szsel(szh).gt.0.5) then
               szsw=szsw+bm1(szi,szj,1,sze)
               szsd=szsd+bm1(szi,szj,1,sze)*(szpn-szpo)
            endif
         enddo
         enddo
         enddo
         szsw=glsum(szsw,1)
         szsd=glsum(szsd,1)
         if (szsw.le.0.) call exitt
         szshift=szsd/szsw
         do szh=1,sznloc
            if (szmark(szh).gt.0.5)
     $         szlift(szh)=sznew(szh)-szold(szh)-szshift
         enddo
c        Solve L_FF dp_F = -L_FC dp_C with production PPE operator.
         call invers2(szh1,vtrans,sznloc)
         call rzero(szh2,sznloc)
         call setsolv
         call axhelm(szrhs,szlift,szh1,szh2,1,1)
         call chsign(szrhs,sznloc)
         call hmholtz('PRES',szdp,szrhs,szh1,szh2,pmask,
     $        vmult,1,1.d-10,max(nmxp,2000),1)
c        HMHoltz assembles/masks RHS in-place.
         szbn=sqrt(max(0.,glsc3(szrhs,szrhs,vmult,sznloc)
     $         /volvm1))
         call add2(szdp,szlift,sznloc)
         call axhelm(sztmp,szdp,szh1,szh2,1,1)
         call dssum(sztmp,lx1,ly1,lz1)
         call col2(sztmp,pmask,sznloc)
         szrn=sqrt(max(0.,glsc3(sztmp,sztmp,vmult,sznloc)
     $         /volvm1))
         szfix=0.
         do szh=1,sznloc
            if (szmark(szh).gt.0.5.or.szbase(szh).lt.0.5)
     $       szfix=max(szfix,abs(szdp(szh)-szlift(szh)))
         enddo
         szfix=glmax(szfix,1)
         call copy(sztmp,szdp,sznloc)
         call dsop(sztmp,'MAX',lx1,ly1,lz1)
         call copy(szrhs,szdp,sznloc)
         call dsop(szrhs,'MIN',lx1,ly1,lz1)
         call sub2(sztmp,szrhs,sznloc)
         szshare=glamax(sztmp,sznloc)
         if (.not.all(ieee_is_finite(szdp(1:sznloc))).or.
     $       .not.ieee_is_finite(szrn).or.
     $       .not.ieee_is_finite(szbn).or.
     $       szrn.gt.max(1.d-9,1.d-7*szbn).or.
     $       szfix.gt.1.d-10.or.szshare.gt.1.d-10) then
            if (nid.eq.0) write(6,*) 'SZ PPE FAIL',
     $          szmode,szrn,szbn,szfix,szshare
            call exitt
         endif
c        Frozen momentum response at mature BDF2 coefficient 3/2.
c        H du = -G dp, all original velocity constraints homogeneous.
         bd(1)=1.5d0
         call sethlm(szh1,szh2,-1)
         call rzero(szg3,sznloc)
         call opgrad(szgz,szgr,szg3,szdp)
         call col2(szgr,omask,sznloc)
         call chsign(szgz,sznloc)
         call chsign(szgr,sznloc)
         call setsolv
         call hmholtz('VELX',szuz,szgz,szh1,szh2,v1mask,
     $        vmult,1,1.d-10,max(nmxv,500),1)
         call setsolv
         call hmholtz('VELY',szur,szgr,szh1,szh2,v2mask,
     $        vmult,1,1.d-10,max(nmxv,500),2)
         call sz_response(szuzerr,szuznorm,szuz,szgz,
     $         szh1,szh2,v1mask,sztmp,1)
         call sz_response(szurerr,szurnorm,szur,szgr,
     $         szh1,szh2,v2mask,sztmp,2)
         szunfix=0.
         szh=0
         do sze=1,nelv
         do szj=1,ly1
         do szi=1,lx1
            szh=szh+1
            if (v1mask(szi,szj,1,sze).lt.0.5)
     $          szunfix=max(szunfix,abs(szuz(szh)))
            if (v2mask(szi,szj,1,sze).lt.0.5)
     $          szunfix=max(szunfix,abs(szur(szh)))
         enddo
         enddo
         enddo
         szunfix=glmax(szunfix,1)
         szpmax=glamax(szdp,sznloc)
         szumax=max(glamax(szuz,sznloc),glamax(szur,sznloc))
         if (.not.all(ieee_is_finite(szuz(1:sznloc))).or.
     $       .not.all(ieee_is_finite(szur(1:sznloc))).or.
     $       .not.ieee_is_finite(szuzerr).or.
     $       .not.ieee_is_finite(szurerr).or.
     $       .not.ieee_is_finite(szuznorm).or.
     $       .not.ieee_is_finite(szurnorm).or.
     $       szuzerr.gt.max(1.d-7,1.d-7*szuznorm).or.
     $       szurerr.gt.max(1.d-7,1.d-7*szurnorm).or.
     $       szunfix.gt.1.d-10) then
            if (nid.eq.0) write(6,*) 'SZ MOM FAIL',
     $        szmode,szuzerr,szurerr,szunfix
            call exitt
         endif
         if (nid.eq.0) write(86,'(4i10,1p14e24.15)')
     $      szmode,szstep,szkind,szouter,szs0,szcnt,
     $      szshift,szbn,szrn,szfix,szshare,szuznorm,
     $      szuzerr,szurnorm,szurerr,szunfix,szpmax,szumax
         szcount=0
         do sze=1,nelv
            szg=lglel(sze)
            if (szg.ne.71.and.szg.ne.72.and.szg.ne.73.and.
     $          szg.ne.74.and.szg.ne.232.and.szg.ne.233) cycle
            do szj=1,ly1
            do szi=1,lx1
               szh=szi+lx1*(szj-1)+lx1*ly1*(sze-1)
               szcount=szcount+1
               write(87,'(4i10,1p12e25.16)')
     $          szmode,szg,szi,szj,xm1(szi,szj,1,sze),
     $          ym1(szi,szj,1,sze),szmark(szh),szsel(szh),
     $          szbase(szh),szold(szh),sznew(szh),szlift(szh),
     $          szdp(szh),szuz(szh),szur(szh),pmask(szi,szj,1,sze)
            enddo
            enddo
         enddo
         if (iglsum(szcount,1).ne.486) call exitt
      enddo
      close(88)
      close(87)
      if (nid.eq.0) close(86)
      param(21)=szp21
      param(22)=szp22
      bd(1)=szbd
      tolps=sztolps
      restol(ifield)=szrestol
      if (nid.eq.0) then
         open(unit=85,file='SZ_COMPLETE',status='new')
         write(85,'(a)') '4 frozen responses complete'
         close(85)
         write(6,*) 'STAGE9Z FROZEN COMPLETE'
      endif
      call nekgsync
      call exitt
      end
c-----------------------------------------------------------------------
      subroutine sz_response(err,rnorm,du,rhs,h1,h2,msk,tmp,isd)
      include 'SIZE'
      include 'TOTAL'
      integer sn
      parameter(sn=lx1*ly1*lz1*lelv)
      real du(sn),rhs(sn),h1(sn),h2(sn),msk(sn),tmp(sn)
      real err,rnorm,vlsc32
      integer isd,n
      n=lx1*ly1*lz1*nelv
      call col3(tmp,rhs,binvm1,n)
      rnorm=sqrt(max(0.,glsc3(tmp,rhs,vmult,n)/volvm1))
      call axhelm(tmp,du,h1,h2,1,isd)
      call dssum(tmp,lx1,ly1,lz1)
      call col2(tmp,msk,n)
      call sub2(tmp,rhs,n)
      err=sqrt(max(0.,glsum(vlsc32(tmp,vmult,binvm1,n),1)
     $       /volvm1))
      return
      end
