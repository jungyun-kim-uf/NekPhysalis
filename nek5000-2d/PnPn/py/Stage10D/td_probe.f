c     Stage10D: independent arrays; no solution overwrite.
      subroutine td_probe
      include 'SIZE'
      include 'TOTAL'
      integer nx
      parameter(nx=lx1*ly1*lz1*lelv)
      real xu(nx),xv(nx),xw(nx),xp0(nx),xf(nx),yf(nx),pf(nx)
      real ax(nx),ay(nx),az(nx),gx(nx),gy(nx),gz(nx)
      real hxa(nx),hxb(nx),dx0(nx),pl(nx),sxpm(nx),xsel(nx)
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
      call rzero(xsel,xn)
      xh=0
      do xe=1,nelv
      do xj=1,ly1
      do xi=1,lx1
         xh=xh+1
         if (mc(xi,xj,1,xe).eq.1) xsel(xh)=1.
         if (mi(xi,xj,1,xe).eq.1.or.mc(xi,xj,1,xe).eq.1)
     $       sxpm(xh)=0.
      enddo
      enddo
      enddo
      call dsop(sxpm,'MIN',lx1,ly1,lz1)
      call dsop(xsel,'MAX',lx1,ly1,lz1)
      write(xname,'(a,i6.6,a)') 'td_rows_rank',nid,'.dat'
      open(unit=87,file=xname,status='new',iostat=xio)
      if (xio.ne.0) call exitt
      open(unit=88,file='td_manufactured.dat',status='old')
      read(88,*) xnf,xrows
      if (xnf.ne.28.or.mod(xrows,28).ne.0) call exitt
      do xmode=1,28
         call rzero(xu,xn)
         call rzero(xv,xn)
         call rzero(xw,xn)
         call rzero(xp0,xn)
         call rzero(xf,xn)
         call rzero(yf,xn)
         call rzero(pf,xn)
         xcount=0
         xerr=0.
         do xq=1,xrows/28
            read(88,*) xl,xg,xi,xj,xz,xr,xxu,xxv,xxp,
     $                  xxf,xyf,xpf
            if (xl.ne.xmode) call exitt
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
         if (iglsum(xcount,1)*28.ne.xrows.or.
     $       glmax(xerr,1).gt.1.e-10) call exitt
c        Native local OPDIV and CDTP; no production field changes.
         call opdiv(dx0,xu,xv,xw)
         call copy(pl,dx0,xn)
         call dssum(dx0,lx1,ly1,lz1)
         call cdtp(px,xu,rxm1,sxm1,txm1,1)
         call cdtp(py,xv,rym1,sym1,tym1,1)
         call add2(px,py,xn)
         call copy(ax,px,xn)
         call dssum(px,lx1,ly1,lz1)
c        Export all 8 patch elements, local and assembled terms.
         do xe=1,nelv
            xg=lglel(xe)
            if (.not.((xg.ge.71.and.xg.le.74).or.
     $                (xg.ge.231.and.xg.le.234))) cycle
            do xj=1,ly1
            do xi=1,lx1
               xh=xi+lx1*(xj-1)+lx1*ly1*(xe-1)
               write(87,'(4i8,18es25.16)') xmode,xg,xi,xj,
     $          xm1(xi,xj,1,xe),ym1(xi,xj,1,xe),
     $          bm1(xi,xj,1,xe),binvm1(xi,xj,1,xe),
     $          vmult(xi,xj,1,xe),v1mask(xi,xj,1,xe),
     $          v2mask(xi,xj,1,xe),sxpm(xh),
     $          xu(xh),xv(xh),xp0(xh),pl(xh),dx0(xh),
     $          ax(xh),px(xh),omask(xi,xj,1,xe),
     $          baxm1(xi,xj,1,xe),xsel(xh)
            enddo
            enddo
         enddo
      enddo
      close(88)
      close(87)
      call nekgsync()
      if (nid.eq.0) then
         open(unit=87,file='TD_COMPLETE',status='new')
         write(87,*) '28 divergence probes complete'
         close(87)
         write(6,*) 'STAGE10D PROBE COMPLETE'
      endif
      call nekgsync()
c     Intentional diagnostic-only stop before crespsp/velocity solve.
      call nek_die(0)
      end
