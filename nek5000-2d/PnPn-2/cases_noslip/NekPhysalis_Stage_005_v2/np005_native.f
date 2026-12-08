c     Stage005: direct tensor evaluation on actual affine native nodes.
c     Fixed sphere, axisymmetric no swirl; no modification of fields.
      subroutine np005_weights(n,x,q,w)
      integer n,i,j
      real x(n),q,w(n),b(n),s,d
      do i=2,n
         if (.not.(x(i).gt.x(i-1))) call exitt
      enddo
      do i=1,n
         if (abs(q-x(i)).le.8.0d-15) then
            do j=1,n
               w(j)=0.0
            enddo
            w(i)=1.0
            return
         endif
      enddo
      do i=1,n
         b(i)=1.0
         do j=1,n
            if (i.ne.j) b(i)=b(i)*(x(i)-x(j))
         enddo
         w(i)=1.0/(b(i)*(q-x(i)))
      enddo
      s=0.0
      do i=1,n
         s=s+w(i)
      enddo
      if (.not.(abs(s).gt.0.0)) call exitt
      do i=1,n
         w(i)=w(i)/s
      enddo
      return
      end

      subroutine np005_setup(ng,xx,yy,el,qwx,qwy,qpx,qpy)
      include 'SIZE'
      include 'TOTAL'
      integer ng,el(ng),i,j,k,e,g,owner,ig,iglmin
      real xx(ng),yy(ng),qwx(lx1,ng),qwy(ly1,ng)
      real qpx(lx2,ng),qpy(ly2,ng),xx1(lx1),yy1(ly1)
      real xx2(lx2),yy2(ly2),xl,xh,yl,yh,hx,hy,eps
      if (ldim.ne.2.or..not.ifaxis.or.lx2.ne.lx1-2) then
         if (nid.eq.0) write(6,*) 'NP005 unsupported discretization'
         call exitt
      endif
      do k=1,ng
         owner=huge(owner)
         el(k)=0
         do e=1,nelv
            xl=xm1(1,1,1,e)
            xh=xm1(lx1,1,1,e)
            yl=ym1(1,1,1,e)
            yh=ym1(1,ly1,1,e)
            hx=xh-xl
            hy=yh-yl
            if (.not.(hx.gt.0.0.and.hy.gt.0.0)) then
               call exitt
            endif
            eps=1.0d-10*max(hx,hy)
            if (xx(k).lt.xl-eps.or.xx(k).gt.xh+eps.or.
     $          yy(k).lt.yl-eps.or.yy(k).gt.yh+eps) cycle
            if (lglel(e).lt.owner) then
               owner=lglel(e)
               el(k)=e
            endif
         enddo
         ig=iglmin(owner,1)
         if (ig.eq.huge(owner)) then
            if (nid.eq.0) write(6,*) 'NP005 uncovered point',k
            call exitt
         endif
         if (owner.ne.ig) el(k)=0
         e=el(k)
         if (e.eq.0) cycle
         xl=xm1(1,1,1,e)
         yl=ym1(1,1,1,e)
         hx=xm1(lx1,1,1,e)-xl
         hy=ym1(1,ly1,1,e)-yl
         eps=1.0d-10*max(hx,hy)
         do i=1,lx1
            xx1(i)=(xm1(i,1,1,e)-xl)/hx
         enddo
         do j=1,ly1
            yy1(j)=(ym1(1,j,1,e)-yl)/hy
         enddo
         do i=1,lx2
            xx2(i)=(xm2(i,1,1,e)-xl)/hx
         enddo
         do j=1,ly2
            yy2(j)=(ym2(1,j,1,e)-yl)/hy
         enddo
c        Verify live physical coordinates against native Nek abscissae.
c        Geometry check only; no change to physics or solver tolerance.
         do i=1,lx1
            if (.not.(abs(2*xx1(i)-1-zgm1(i,1))
     $          .le.1.0d-9)) call exitt
         enddo
         do i=1,lx2
            if (.not.(abs(2*xx2(i)-1-zgm2(i,1))
     $          .le.1.0d-9)) call exitt
         enddo
         do j=1,ly1
            if (ifrzer(e)) then
               if (.not.(abs(2*yy1(j)-1-zam1(j))
     $             .le.1.0d-9)) call exitt
            else
               if (.not.(abs(2*yy1(j)-1-zgm1(j,2))
     $             .le.1.0d-9)) call exitt
            endif
         enddo
         do j=1,ly2
            if (ifrzer(e)) then
               if (.not.(abs(2*yy2(j)-1-zam2(j))
     $             .le.1.0d-9)) call exitt
            else
               if (.not.(abs(2*yy2(j)-1-zgm2(j,2))
     $             .le.1.0d-9)) call exitt
            endif
         enddo
         do j=1,ly1
         do i=1,lx1
            if (abs(xm1(i,j,1,e)-xl-hx*xx1(i)).gt.eps.or.
     $          abs(ym1(i,j,1,e)-yl-hy*yy1(j)).gt.eps) call exitt
         enddo
         enddo
         do j=1,ly2
         do i=1,lx2
            if (abs(xm2(i,j,1,e)-xl-hx*xx2(i)).gt.eps.or.
     $          abs(ym2(i,j,1,e)-yl-hy*yy2(j)).gt.eps) call exitt
         enddo
         enddo
         call np005_weights(lx1,xx1,(xx(k)-xl)/hx,qwx(1,k))
         call np005_weights(ly1,yy1,(yy(k)-yl)/hy,qwy(1,k))
         call np005_weights(lx2,xx2,(xx(k)-xl)/hx,qpx(1,k))
         call np005_weights(ly2,yy2,(yy(k)-yl)/hy,qpy(1,k))
      enddo
      return
      end

      subroutine np005_eval(ng,el,qwx,qwy,qpx,qpy,u,v,p,vals)
      include 'SIZE'
      include 'TOTAL'
      integer ng,el(ng),k,i,j,e
      real qwx(lx1,ng),qwy(ly1,ng),qpx(lx2,ng),qpy(ly2,ng)
      real u(lx1,ly1,lz1,lelv),v(lx1,ly1,lz1,lelv)
      real p(lx2,ly2,lz2,lelv),vals(4,ng),wrk(4,ng),w
      call rzero(vals,4*ng)
      do k=1,ng
         e=el(k)
         if (e.eq.0) cycle
         vals(4,k)=1.0
         do j=1,ly1
         do i=1,lx1
            w=qwx(i,k)*qwy(j,k)
            vals(1,k)=vals(1,k)+w*u(i,j,1,e)
            vals(2,k)=vals(2,k)+w*v(i,j,1,e)
         enddo
         enddo
         do j=1,ly2
         do i=1,lx2
            vals(3,k)=vals(3,k)+qpx(i,k)*qpy(j,k)*p(i,j,1,e)
         enddo
         enddo
      enddo
      call gop(vals,wrk,'+  ',4*ng)
      do k=1,ng
         if (vals(4,k).ne.1.0) call exitt
      enddo
      return
      end

      subroutine np005_extract(ng,xx,yy,uz,ur,pp,active)
      include 'SIZE'
      include 'TOTAL'
      integer ng,active,k,fu
      integer el(48)
      real xx(ng),yy(ng),uz(ng),ur(ng),pp(ng)
      real qwx(lx1,48),qwy(ly1,48),qpx(lx2,48),qpy(ly2,48)
      real vals(4,48),xsave(48),ysave(48)
      logical ready,logit
      save el,qwx,qwy,qpx,qpy,ready,xsave,ysave
      data ready /.false./
      if (ng.ne.48) call exitt
      if (.not.ready) then
         call np005_setup(ng,xx,yy,el,qwx,qwy,qpx,qpy)
         call copy(xsave,xx,ng)
         call copy(ysave,yy,ng)
         ready=.true.
      endif
      do k=1,ng
         if (xx(k).ne.xsave(k).or.yy(k).ne.ysave(k)) call exitt
      enddo
      call np005_eval(ng,el,qwx,qwy,qpx,qpy,vx,vy,pr,vals)
      logit=istep.le.10.or.mod(istep,25).eq.0.or.lastep.eq.1
      if (nid.eq.0.and.logit) then
         open(newunit=fu,file='stage005_sampling.dat',
     $        status='unknown',position='append')
         do k=1,ng
            write(fu,'(3i10,1p9e24.15)') istep,k,active,time,
     $       xx(k),yy(k),uz(k),ur(k),pp(k),vals(1,k),
     $       vals(2,k),vals(3,k)
         enddo
         close(fu)
      endif
      if (active.eq.1) then
         do k=1,ng
            uz(k)=vals(1,k)
            ur(k)=vals(2,k)
            pp(k)=vals(3,k)
         enddo
      endif
      return
      end

      subroutine np005_wall_phase(u,v,phase)
      include 'SIZE'
      include 'TOTAL'
      integer ng
      parameter(ng=192)
      integer phase,k,fu,el(ng),laststep,lastphase
      real u(lx1,ly1,lz1,lelv),v(lx1,ly1,lz1,lelv)
      real xx(ng),yy(ng),qwx(lx1,ng),qwy(ly1,ng)
      real qpx(lx2,ng),qpy(ly2,ng),vals(4,ng),theta,np005_pi
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      logical ready
      save el,qwx,qwy,qpx,qpy,ready,xx,yy,laststep,lastphase
      data ready /.false./,laststep/-999/,lastphase/-999/
      if (istep.le.0) return
      if (.not.(istep.le.10.or.mod(istep,25).eq.0.or.
     $    lastep.eq.1)) return
      if (phys_a.le.0.0) call exitt
      if (.not.ready) then
         np005_pi=4.0*atan(1.0)
         do k=1,ng
            theta=np005_pi*(k-0.5)/ng
            xx(k)=phys_zp+phys_a*cos(theta)
            yy(k)=phys_a*sin(theta)
         enddo
         call np005_setup(ng,xx,yy,el,qwx,qwy,qpx,qpy)
         ready=.true.
      endif
      if (laststep.eq.istep.and.lastphase.eq.phase) return
      laststep=istep
      lastphase=phase
      call np005_eval(ng,el,qwx,qwy,qpx,qpy,u,v,pr,vals)
      if (nid.eq.0) then
         open(newunit=fu,file='stage005_wall_phase.dat',
     $        status='unknown',position='append')
         do k=1,ng
            write(fu,'(3i10,1p5e24.15)') istep,phase,k,time,
     $         xx(k),yy(k),vals(1,k),vals(2,k)
         enddo
         close(fu)
      endif
      return
      end
