c-----------------------------------------------------------------------
c     Stage10B: read-only signed PLAN4 RHS decomposition.
c     No physical field, pressure RHS or mask is overwritten.
      logical function tb_active()
      include 'SIZE'
      include 'TSTEP'
      tb_active=istep.eq.1.or.istep.eq.2.or.istep.eq.3
     $ .or.istep.eq.10.or.istep.eq.100.or.istep.eq.1000
     $ .or.istep.eq.2500.or.istep.eq.5000.or.istep.eq.10000
     $ .or.istep.eq.19998.or.istep.eq.19999
     $ .or.istep.eq.20000.or.istep.eq.20001.or.istep.eq.20002
     $ .or.istep.eq.30000.or.istep.eq.39998.or.istep.eq.39999
     $ .or.istep.eq.40000
      return
      end

      subroutine tb_fstage(kk)
      include 'SIZE'
      include 'TOTAL'
      integer tbnn
      parameter (tbnn=lx1*ly1*lz1*lelv)
      real tbf(tbnn,2,6),tbv(tbnn,2,2)
      real tbr(tbnn,5),tbm(tbnn,7)
      real tbl(tbnn,15),tba(tbnn,15)
      integer tbstep,tbfcount,tbpcount,tbvcount,tbready
      common /tb10b_r/ tbf,tbv,tbr,tbm,tbl,tba
      common /tb10b_i/ tbstep,tbfcount,tbpcount,tbvcount,tbready
      save /tb10b_r/,/tb10b_i/
      integer kk,tn
      logical tb_active
      if (.not.tb_active()) return
      if (kk.eq.1) then
         tbstep=istep
         tbfcount=0
         tbpcount=0
         tbvcount=0
         tbready=0
      endif
      if (tbstep.ne.istep.or.kk.ne.tbfcount+1) then
         if (nid.eq.0) write(6,*) 'TB FATAL makef sequence',istep,kk
         call exitt
      endif
      tn=lx1*ly1*lz1*nelv
      call copy(tbf(1,1,kk),bfx,tn)
      call copy(tbf(1,2,kk),bfy,tn)
      tbfcount=kk
      return
      end

      subroutine tb_vstage(kk,xx,yy)
      include 'SIZE'
      include 'TOTAL'
      integer tbnn
      parameter (tbnn=lx1*ly1*lz1*lelv)
      real tbf(tbnn,2,6),tbv(tbnn,2,2)
      real tbr(tbnn,5),tbm(tbnn,7)
      real tbl(tbnn,15),tba(tbnn,15)
      integer tbstep,tbfcount,tbpcount,tbvcount,tbready
      common /tb10b_r/ tbf,tbv,tbr,tbm,tbl,tba
      common /tb10b_i/ tbstep,tbfcount,tbpcount,tbvcount,tbready
      save /tb10b_r/,/tb10b_i/
      integer kk,tn
      real xx(tbnn),yy(tbnn)
      logical tb_active
      if (.not.tb_active()) return
      if (tbstep.ne.istep.or.tbfcount.ne.6.or.
     $    kk.ne.tbvcount+1) then
         if (nid.eq.0) write(6,*) 'TB FATAL visc sequence',istep,kk
         call exitt
      endif
      tn=lx1*ly1*lz1*nelv
      call copy(tbv(1,1,kk),xx,tn)
      call copy(tbv(1,2,kk),yy,tn)
      tbvcount=kk
      return
      end

      subroutine tb_pstage(kk,rr)
      include 'SIZE'
      include 'TOTAL'
      integer tbnn
      parameter (tbnn=lx1*ly1*lz1*lelv)
      real tbf(tbnn,2,6),tbv(tbnn,2,2)
      real tbr(tbnn,5),tbm(tbnn,7)
      real tbl(tbnn,15),tba(tbnn,15)
      integer tbstep,tbfcount,tbpcount,tbvcount,tbready
      common /tb10b_r/ tbf,tbv,tbr,tbm,tbl,tba
      common /tb10b_i/ tbstep,tbfcount,tbpcount,tbvcount,tbready
      save /tb10b_r/,/tb10b_i/
      integer kk,tn
      real rr(tbnn)
      logical tb_active
      if (.not.tb_active()) return
      if (tbstep.ne.istep.or.tbfcount.ne.6.or.
     $    tbvcount.ne.2.or.kk.ne.tbpcount+1) then
         if (nid.eq.0) write(6,*) 'TB FATAL pressure sequence',istep,kk
         call exitt
      endif
      tn=lx1*ly1*lz1*nelv
      call copy(tbr(1,kk),rr,tn)
      if (kk.eq.1) then
         call copy(tbm(1,1),pmask,tn)
         call copy(tbm(1,2),pr,tn)
         call copy(tbm(1,3),vx_e,tn)
         call copy(tbm(1,4),vy_e,tn)
         call copy(tbm(1,5),vx,tn)
         call copy(tbm(1,6),vy,tn)
         call copy(tbm(1,7),qtl,tn)
      endif
      tbpcount=kk
      return
      end

c     Apply the SAME gather-sum, inverse mass and CDTP sequence as
c     crespsp, on independent work arrays.
      subroutine tb_cdtp(xx,yy,rr)
      include 'SIZE'
      include 'TOTAL'
      integer tbnn,tn
      parameter (tbnn=lx1*ly1*lz1*lelv)
      real xx(tbnn),yy(tbnn),rr(tbnn)
      real zz(tbnn),wr(tbnn)
      save zz,wr
      tn=lx1*ly1*lz1*nelv
      call rzero(zz,tn)
      call opdssum(xx,yy,zz)
      call col2(xx,binvm1,tn)
      call col2(yy,binvm1,tn)
      call cdtp(rr,xx,rxm1,sxm1,txm1,1)
      call cdtp(wr,yy,rym1,sym1,tym1,1)
      call add2(rr,wr,tn)
      return
      end

      subroutine tb_split(tb_live)
      use,intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer tbnn
      parameter (tbnn=lx1*ly1*lz1*lelv)
      real tbf(tbnn,2,6),tbv(tbnn,2,2)
      real tbr(tbnn,5),tbm(tbnn,7)
      real tbl(tbnn,15),tba(tbnn,15)
      integer tbstep,tbfcount,tbpcount,tbvcount,tbready
      common /tb10b_r/ tbf,tbv,tbr,tbm,tbl,tba
      common /tb10b_i/ tbstep,tbfcount,tbpcount,tbvcount,tbready
      save /tb10b_r/,/tb10b_i/
      integer tn,ii,kk,fu
      real xx(tbnn),yy(tbnn),work(tbnn),tb_live(tbnn)
      real tb_bx(tbnn),tb_by(tbnn),tbguard
      real volerr,rhserr,volscale,rhsscale,ans(15)
      real pmax,rhocon,mucon,qmax,other
      logical tb_active
      save xx,yy,work,tb_bx,tb_by
      if (.not.tb_active()) return
      if (tbstep.ne.istep.or.tbpcount.ne.5.or.tbready.ne.0)
     $    call exitt
c     Only this fixed, constant-density, no-swirl PNPN formulation.
      if (ldim.ne.2.or..not.ifaxis.or..not.ifsplit.or.ifstrs
     $    .or.iflomach.or.ifchar.or..not.iftran
     $    .or.ifmvbd.or.ifcyclic.or.ifield.ne.1) then
         if (nid.eq.0) write(6,*) 'TB FATAL unsupported formulation'
         call exitt
      endif
      tn=lx1*ly1*lz1*nelv
      rhocon=0.0
      mucon=0.0
      do ii=1,tn
         rhocon=max(rhocon,abs(vtrans(ii,1,1,1,1)-1.0))
         mucon=max(mucon,abs(vdiff(ii,1,1,1,1)-1.d-4))
      enddo
      rhocon=glmax(rhocon,1)
      mucon=glmax(mucon,1)
      if (rhocon.gt.1.d-12.or.mucon.gt.1.d-12) call exitt

      call copy(tb_bx,bfx,tn)
      call copy(tb_by,bfy,tn)
      call copy(tbl(1,1),tbr(1,1),tn)
c     2 user current; 3 pre-convection extras; 4 convection current;
c     5 post-convection extras; 6 AB lag; 7 BDF; 8 post-BDF;
c     9 negative viscous curl-curl; 10 remaining viscous/QTL vector.
      do kk=2,10
         do ii=1,tn
            if (kk.eq.2) then
               xx(ii)=ab(1)*tbf(ii,1,1)
               yy(ii)=ab(1)*tbf(ii,2,1)
            else if (kk.ge.3.and.kk.le.5) then
               xx(ii)=ab(1)*(tbf(ii,1,kk-1)-tbf(ii,1,kk-2))
               yy(ii)=ab(1)*(tbf(ii,2,kk-1)-tbf(ii,2,kk-2))
            else if (kk.eq.6) then
               xx(ii)=tbf(ii,1,5)/vtrans(ii,1,1,1,1)
     $               -ab(1)*tbf(ii,1,4)
               yy(ii)=tbf(ii,2,5)/vtrans(ii,1,1,1,1)
     $               -ab(1)*tbf(ii,2,4)
            else if (kk.eq.7) then
               xx(ii)=(tbf(ii,1,6)-tbf(ii,1,5))
     $               /vtrans(ii,1,1,1,1)
               yy(ii)=(tbf(ii,2,6)-tbf(ii,2,5))
     $               /vtrans(ii,1,1,1,1)
            else if (kk.eq.8) then
               xx(ii)=(bfx(ii,1,1,1)-tbf(ii,1,6))
     $               /vtrans(ii,1,1,1,1)
               yy(ii)=(bfy(ii,1,1,1)-tbf(ii,2,6))
     $               /vtrans(ii,1,1,1,1)
            else if (kk.eq.9) then
               xx(ii)=-tbv(ii,1,1)*vdiff(ii,1,1,1,1)
     $                /vtrans(ii,1,1,1,1)
               yy(ii)=-tbv(ii,2,1)*vdiff(ii,1,1,1,1)
     $                /vtrans(ii,1,1,1,1)
            else
               xx(ii)=-tbv(ii,1,2)+tbv(ii,1,1)
     $                *vdiff(ii,1,1,1,1)/vtrans(ii,1,1,1,1)
               yy(ii)=-tbv(ii,2,2)+tbv(ii,2,1)
     $                *vdiff(ii,1,1,1,1)/vtrans(ii,1,1,1,1)
            endif
         enddo
         call tb_cdtp(xx,yy,tbl(1,kk))
      enddo
c     11 actual volume; 12 QTL mass; 13 face terms; 14 ORTHO;
c     15 actual final increment RHS.  Snapshot differences preserve
c     signs and do not depend on reconstructing undocumented terms.
      do kk=11,14
         call sub3(tbl(1,kk),tbr(1,kk-9),tbr(1,kk-10),tn)
      enddo
      call copy(tbl(1,15),tbr(1,5),tn)
      do kk=1,15
         call copy(tba(1,kk),tbl(1,kk),tn)
         call dssum(tba(1,kk),lx1,ly1,lz1)
         do ii=1,tn
            work(ii)=tba(ii,kk)**2*tbm(ii,1)
     $               *vmult(ii,1,1,1)*binvm1(ii,1,1,1)
         enddo
         ans(kk)=sqrt(max(0.0,glsum(work,tn)))
      enddo
      do ii=1,tn
         work(ii)=sum(tba(ii,2:10))-tba(ii,11)
      enddo
      volerr=glamax(work,tn)
      volscale=max(1.d-30,maxval(ans(2:11)))
c     Use global MAX scale of assembled component rows (not RMS).
      volscale=glamax(tba(1,2),tn)
      do kk=3,11
         volscale=max(volscale,glamax(tba(1,kk),tn))
      enddo
      do ii=1,tn
         work(ii)=tba(ii,1)+sum(tba(ii,11:14))-tba(ii,15)
      enddo
      rhserr=glamax(work,tn)
      rhsscale=glamax(tba(1,1),tn)
      do kk=11,15
         rhsscale=max(rhsscale,glamax(tba(1,kk),tn))
      enddo
      if (.not.all(ieee_is_finite(ans)).or.
     $    .not.ieee_is_finite(volerr).or.
     $    .not.ieee_is_finite(rhserr)) call exitt
c     Diagnostic assertion, not a solver residual/tolerance change.
      if (volerr.gt.max(1.d-13,5.d-11*volscale).or.
     $    rhserr.gt.max(1.d-13,5.d-11*rhsscale)) then
         if (nid.eq.0) write(6,*) 'TB FATAL closure',
     $    istep,volerr,volscale,rhserr,rhsscale
         call exitt
      endif
      tbguard=0.0
      do ii=1,tn
         tbguard=max(tbguard,abs(tb_live(ii)-tbr(ii,5)))
         tbguard=max(tbguard,abs(pr(ii,1,1,1)-tbm(ii,2)))
         tbguard=max(tbguard,abs(vx(ii,1,1,1)-tbm(ii,5)))
         tbguard=max(tbguard,abs(vy(ii,1,1,1)-tbm(ii,6)))
         tbguard=max(tbguard,abs(pmask(ii,1,1,1)-tbm(ii,1)))
         tbguard=max(tbguard,abs(bfx(ii,1,1,1)-tb_bx(ii)))
         tbguard=max(tbguard,abs(bfy(ii,1,1,1)-tb_by(ii)))
      enddo
      tbguard=glmax(tbguard,1)
      if (tbguard.ne.0.0) then
         if (nid.eq.0) write(6,*) 'TB FATAL live arrays',tbguard
         call exitt
      endif
      qmax=glamax(tbm(1,7),tn)
      if (nid.eq.0) then
         open(newunit=fu,file='tb_rhs_history.dat',
     $    status='unknown',position='append')
         write(fu,'(i10,1p28e25.16)') istep,time,bd(1),ab(1),
     $       ab(2),ab(3),volerr,volscale,rhserr,rhsscale,
     $       qmax,rhocon,mucon,ans,tbguard
         close(fu)
      endif
      tbready=1
      return
      end

      subroutine tb_emit
      include 'SIZE'
      include 'TOTAL'
      integer tbnn
      parameter (tbnn=lx1*ly1*lz1*lelv)
      real tbf(tbnn,2,6),tbv(tbnn,2,2)
      real tbr(tbnn,5),tbm(tbnn,7)
      real tbl(tbnn,15),tba(tbnn,15)
      integer tbstep,tbfcount,tbpcount,tbvcount,tbready
      common /tb10b_r/ tbf,tbv,tbr,tbm,tbl,tba
      common /tb10b_i/ tbstep,tbfcount,tbpcount,tbvcount,tbready
      save /tb10b_r/,/tb10b_i/
      real tgacc(tbnn,2)
      common /tg10g_acc/ tgacc
      save /tg10g_acc/
      integer ee,ii,jj,hh,eg,kk,fu
      logical tb_active
      character*32 fn
      if (.not.tb_active()) return
      if (tbready.ne.1.or.tbstep.ne.istep) call exitt
      write(fn,'(a,i5.5,a)') 'tb_rows_rank',nid,'.dat'
      open(newunit=fu,file=trim(fn),status='unknown',
     $ position='append')
      do ee=1,nelv
         eg=lglel(ee)
         if (.not.((eg.ge.71.and.eg.le.74).or.
     $             (eg.ge.231.and.eg.le.234))) cycle
         do jj=1,ly1
         do ii=1,lx1
            hh=ii+lx1*(jj-1+ly1*(ee-1))
            write(fu,'(4i10,1p48e25.16)') istep,eg,ii,jj,
     $       time,xm1(ii,jj,1,ee),ym1(ii,jj,1,ee),
     $       bm1(ii,jj,1,ee),binvm1(ii,jj,1,ee),
     $       vmult(ii,jj,1,ee),tbm(hh,1),
     $       v1mask(ii,jj,1,ee),v2mask(ii,jj,1,ee),
     $       (tbm(hh,kk),kk=2,7),
     $       pr(ii,jj,1,ee),vx(ii,jj,1,ee),vy(ii,jj,1,ee),
     $       (tbl(hh,kk),kk=1,15),(tba(hh,kk),kk=1,15)
         enddo
         enddo
      enddo
      close(fu)
c     Stage10G: retain unassembled vectors, before mass inverse/CDTP.
      write(fn,'(a,i5.5,a)') 'tg_vector_rank',nid,'.dat'
      open(newunit=fu,file=trim(fn),status='unknown',
     $ position='append')
      do ee=1,nelv
         eg=lglel(ee)
         if (.not.((eg.ge.71.and.eg.le.74).or.
     $             (eg.ge.231.and.eg.le.234))) cycle
         do jj=1,ly1
         do ii=1,lx1
            hh=ii+lx1*(jj-1+ly1*(ee-1))
            write(fu,'(4i10,1p32e25.16)') istep,eg,ii,jj,
     $       time,xm1(ii,jj,1,ee),ym1(ii,jj,1,ee),
     $       bm1(ii,jj,1,ee),binvm1(ii,jj,1,ee),
     $       bfx(ii,jj,1,ee),bfy(ii,jj,1,ee),
     $       (tbf(hh,1,kk),tbf(hh,2,kk),kk=1,6),
     $       (tbv(hh,1,kk),tbv(hh,2,kk),kk=1,2),
     $       vx(ii,jj,1,ee),vy(ii,jj,1,ee),pr(ii,jj,1,ee),
     $       tbm(hh,1),v1mask(ii,jj,1,ee),
     $       v2mask(ii,jj,1,ee),bd(1),tgacc(hh,1),tgacc(hh,2)
         enddo
         enddo
      enddo
      close(fu)
      tbready=2
      return
      end

c     Save the actual assembled acceleration immediately before CDTP.
      subroutine tg_accel(xx,yy)
      include 'SIZE'
      include 'TOTAL'
      integer tbnn,tn
      parameter (tbnn=lx1*ly1*lz1*lelv)
      real xx(tbnn),yy(tbnn),tgacc(tbnn,2)
      common /tg10g_acc/ tgacc
      save /tg10g_acc/
      logical tb_active
      if (.not.tb_active()) return
      tn=lx1*ly1*lz1*nelv
      call copy(tgacc(1,1),xx,tn)
      call copy(tgacc(1,2),yy,tn)
      return
      end
