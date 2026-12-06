c     Stage9Y: independent arrays; no solution overwrite.
      subroutine sy_probe
      include 'SIZE'
      include 'TOTAL'
      integer nx
      parameter(nx=lx1*ly1*lz1*lelv)
      real xu(nx),xv(nx),xw(nx),xp0(nx),xf(nx),yf(nx),pf(nx)
      real ax(nx),ay(nx),az(nx),gx(nx),gy(nx),gz(nx)
      real hxa(nx),hxb(nx),dx0(nx),pl(nx),sxpm(nx)
      real cu(nx),cv(nx),cw(nx),tw1(nx),tw2(nx)
      real x1(nx),x2(nx),x3(nx),px(nx),py(nx)
      integer mi(lx2,ly2,lz2,lelv),mc(lx2,ly2,lz2,lelv)
      common /physalis_masks_p/ mi,mc
      integer xe,xi,xj,xk,xmode,xn,xl,xg,xh,xq,xcount
      integer xnf,xrows,xunit,xio
      real xz,xr,xxu,xxv,xxp,xxf,xyf,xpf,xerr
      character*80 xname
      logical xdone
      save xdone
      data xdone /.false./
      if (xdone) return
      xdone=.true.
      if (.not.ifaxis.or..not.ifsplit.or.ifstrs.or.lx1.ne.9
     $ .or.lx2.ne.9.or.lz1.ne.1) call exitt
      xn=lx1*ly1*lz1*nelv
      call copy(sxpm,pmask,xn)
      xh=0
      do xe=1,nelv
      do xj=1,ly1
      do xi=1,lx1
         xh=xh+1
         if (mi(xi,xj,1,xe).eq.1.or.mc(xi,xj,1,xe).eq.1)
     $       sxpm(xh)=0.
      enddo
      enddo
      enddo
      call dsop(sxpm,'MIN',lx1,ly1,lz1)
      write(xname,'(a,i6.6,a)') 'sy_rows_rank',nid,'.dat'
      open(unit=87,file=xname,status='new',iostat=xio)
      if (xio.ne.0) call exitt
      do xmode=1,12
         call rzero(xu,xn)
         call rzero(xv,xn)
         call rzero(xw,xn)
         call rzero(xp0,xn)
         call rzero(xf,xn)
         call rzero(yf,xn)
         call rzero(pf,xn)
         open(unit=88,file='sy_manufactured.dat',status='old')
         read(88,*) xnf,xrows
         if (xnf.ne.12) call exitt
         xcount=0
         xerr=0.
         do xq=1,xrows
            read(88,*) xl,xg,xi,xj,xz,xr,xxu,xxv,xxp,
     $                  xxf,xyf,xpf
            if (xl.ne.xmode) cycle
            if (xi.lt.1.or.xi.gt.lx1.or.xj.lt.1.or.
     $          xj.gt.ly1) call exitt
            do xe=1,nelv
               if (lglel(xe).ne.xg) cycle
               xh=xi+lx1*(xj-1)+lx1*ly1*(xe-1)
               xerr=max(xerr,abs(xm1(xi,xj,1,xe)-xz),
     $                        abs(ym1(xi,xj,1,xe)-xr))
               xu(xh)=xxu
               xv(xh)=xxv
               xp0(xh)=xxp
               xf(xh)=xxf
               yf(xh)=xyf
               pf(xh)=xpf
               xcount=xcount+1
            enddo
         enddo
         close(88)
         if (iglsum(xcount,1)*12.ne.xrows.or.
     $       glmax(xerr,1).gt.1.e-10) call exitt
c        Steady Stokes operator, not time-discrete momentum.
         call copy(hxa,vdiff,xn)
         call rzero(hxb,xn)
         call oprzero(ax,ay,az)
         call ophx(ax,ay,az,xu,xv,xw,hxa,hxb)
         call oprzero(gx,gy,gz)
         call opgrad(gx,gy,gz,xp0)
         call col2(gy,omask,xn)
         call add2(ax,gx,xn)
         call add2(ay,gy,xn)
         call subcol3(ax,xf,bm1,xn)
         call subcol3(ay,yf,bm1,xn)
         call opdssum(ax,ay,az)
         call opdiv(dx0,xu,xv,xw)
         call dssum(dx0,lx1,ly1,lz1)
c        Scalar pressure Poisson: -lap(p)+div(f) = 0
c        pf is independently evaluated div(f), NOT discrete residual.
         call invers2(hxa,vtrans,xn)
         call axhelm(pl,xp0,hxa,hxb,1,1)
         call admcol3(pl,pf,bm1,1.0,xn)
         call dssum(pl,lx1,ly1,lz1)
c        PLAN4 curl-curl volume source, using actual op_curl/CDTP.
c        S = f - nu curlcurl(u), BDF/outer BC/QTL omitted.
         call oprzero(cu,cv,cw)
         call oprzero(x1,x2,x3)
         call op_curl(cu,cv,cw,xu,xv,xw,.true.,tw1,tw2)
         call col2(cv,omask,xn)
         call col2(cw,omask,xn)
         call op_curl(x1,x2,x3,cu,cv,cw,.true.,tw1,tw2)
         call col2(x2,omask,xn)
         call col2(x3,omask,xn)
         call col2(x1,vdiff,xn)
         call col2(x2,vdiff,xn)
         call sub3(x1,xf,x1,xn)
         call sub3(x2,yf,x2,xn)
         call col2(x1,bm1,xn)
         call col2(x2,bm1,xn)
         call rzero(x3,xn)
         call opdssum(x1,x2,x3)
         call col2(x1,binvm1,xn)
         call col2(x2,binvm1,xn)
         call cdtp(px,x1,rxm1,sxm1,txm1,1)
         call cdtp(py,x2,rym1,sym1,tym1,1)
         call add2(px,py,xn)
         call invers2(hxa,vtrans,xn)
         call axhelm(py,xp0,hxa,hxb,1,1)
         call sub2(px,py,xn)
         call dssum(px,lx1,ly1,lz1)
c        Export assembled residuals at every copy of two cut elements.
         do xe=1,nelv
            xg=lglel(xe)
            if (xg.ne.72.and.xg.ne.73) cycle
            do xj=1,ly1
            do xi=1,lx1
               xh=xi+lx1*(xj-1)+lx1*ly1*(xe-1)
               write(87,'(4i8,13es24.15)') xmode,xg,xi,xj,
     $          xm1(xi,xj,1,xe),ym1(xi,xj,1,xe),
     $          bm1(xi,xj,1,xe),binvm1(xi,xj,1,xe),
     $          vmult(xi,xj,1,xe),v1mask(xi,xj,1,xe),
     $          v2mask(xi,xj,1,xe),sxpm(xh),
     $          ax(xh),ay(xh),dx0(xh),pl(xh),px(xh)
            enddo
            enddo
         enddo
      enddo
      close(87)
      call nekgsync()
      if (nid.eq.0) then
         open(unit=87,file='SY_COMPLETE',status='new')
         write(87,*) '12 manufactured probes complete'
         close(87)
         write(6,*) 'STAGE9Y PROBE COMPLETE'
      endif
      call nekgsync()
c     Intentional diagnostic-only stop before crespsp/velocity solve.
      call nek_die(0)
      end
