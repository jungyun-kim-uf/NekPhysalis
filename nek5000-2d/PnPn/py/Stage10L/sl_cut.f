c-----------------------------------------------------------------------
c Stage10L: deferred physical cut weak operator correction.
c Called once per actual step after pressure lift, before RHS projection.
c Never modifies vx/vy/pr, masks, history or coefficient state.
      subroutine sl_cut_defect
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer nn
      parameter(nn=lx1*ly1*lz1*lelv)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      common /sm_work/ base,mark,sel,tar,rhs,wk
      real xp,yp,zp,up,vp,wp,ox,oy,oz,aa,rhop
      common /physalis_particle/ xp,yp,zp,up,vp,wp,
     $ ox,oy,oz,aa,rhop
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      integer mode,ne,ie(2),le(2),ic,i,j,k,l,el,ih,fu
      integer init,nt,ct
      real xy(81,2,2),mn(81,2),spat(162,243,2)
      real dm(81,81,2),cf(162,10,2),cg(162,2)
      real y(243),tem(81,2),delta(162),c(10)
      real m,fac,gauge,sw,sg,alpha,err,du,du0,df
      real nr,fr,gr,gm,amp,bsum
      save init,mode,ie,le,xy,mn,spat,dm,cf,cg
      data init /0/
      if (init.eq.0) then
         if (lx1.ne.9.or.ly1.ne.9.or.lz1.ne.1.or.
     $       lx2.ne.9.or.ly2.ne.9.or..not.ifaxis.or.
     $       .not.ifsplit.or.ifstrs.or.if3d.or.ifmvbd.or.
     $       abs(aa-0.005d0).gt.1.d-12.or.
     $       abs(xp)+abs(yp)+abs(zp).gt.1.d-12.or.
     $       abs(up)+abs(vp)+abs(wp)+abs(ox)+abs(oy)+
     $       abs(oz).gt.1.d-12) then
            if(nid.eq.0) write(6,*) 'SL FATAL geometry/formulation'
            call exitt
         endif
c        All ranks read the same immutable small coefficient matrix file.
         open(newunit=fu,file='SL_CUT_MATRIX.dat',status='old',
     $        action='read')
         read(fu,*) mode,ne
         if (mode.lt.1.or.mode.gt.4.or.ne.ne.2) call exitt
         ct=0
         do ic=1,2
            read(fu,*) ie(ic)
            do i=1,81
               read(fu,*) xy(i,1,ic),xy(i,2,ic)
            enddo
            do i=1,81
               read(fu,*) mn(i,ic)
            enddo
            do i=1,162
               read(fu,*) (spat(i,j,ic),j=1,243)
            enddo
            do i=1,81
               read(fu,*) (dm(i,j,ic),j=1,81)
            enddo
            do i=1,162
               read(fu,*) (cf(i,j,ic),j=1,10)
            enddo
            do i=1,162
               read(fu,*) cg(i,ic)
            enddo
            le(ic)=0
            do el=1,nelv
               if(lglel(el).eq.ie(ic)) le(ic)=el
            enddo
            el=le(ic)
            if(el.eq.0) cycle
            ct=ct+1
            do i=1,9
            do j=1,9
               k=(i-1)*9+j
               err=max(abs(xm1(i,j,1,el)/aa-xy(k,1,ic)),
     $                 abs(ym1(i,j,1,el)/aa-xy(k,2,ic)))
               m=bm1(i,j,1,el)/aa**3
               if(err.gt.1.d-9.or.
     $            abs(m-mn(k,ic)).gt.1.d-9*mn(k,ic)) then
                  write(6,*) 'SL FATAL node/mass',nid,ie(ic),
     $                i,j,err,m,mn(k,ic)
                  call exitt
               endif
            enddo
            enddo
         enddo
         close(fu)
         ct=iglsum(ct,1)
         if(ct.ne.2) call exitt
         if(nid.eq.0) write(6,*) 'SL INIT mode/cut elements',mode,ct
         init=1
      endif
c     Keep first 100 steps identical; switch on with original beta
c     timescale. No separate sweep parameter; no clipping of correction.
      if(istep.le.100) return
      fac=1.d0-0.99d0**(istep-100)
      nt=lx1*ly1*lz1*nelv
      alpha=aa*bd(1)/dt
c     Pressure gauge from actual cage lift (pr-tar), not BF.
      gauge=0.d0
      if(mode.eq.4) then
         sw=0.d0
         sg=0.d0
         ih=0
         do el=1,nelv
         do j=1,9
         do i=1,9
            ih=ih+1
            if(sel(ih).gt.0.5) then
               m=bm1(i,j,1,el)
               sw=sw+m
               sg=sg+m*(pr(i,j,1,el)-tar(ih))
            endif
         enddo
         enddo
         enddo
         sw=glsum(sw,1)
         sg=glsum(sg,1)
         if(sw.le.0.d0) call exitt
         gauge=sg/sw
      endif
      do i=1,5
         c(2*i-1)=s35p8(i)
         c(2*i)=s35f8(i)
      enddo
      du=0.d0
      nr=0.d0
      fr=0.d0
      bsum=0.d0
      do ic=1,2
         el=le(ic)
         if(el.eq.0) cycle
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            m=bm1(i,j,1,el)
            if(abs(vtrans(i,j,1,el,1)-1.d0).gt.1.d-10.or.
     $         abs(vdiff(i,j,1,el,1)-1.d-4).gt.1.d-12) then
               write(6,*) 'SL FATAL material',nid,ie(ic)
               call exitt
            endif
            y(k)=vx_e(i,j,1,el)
            y(81+k)=vy_e(i,j,1,el)
c           Current committed analytical lift on constrained nodes.
            if(v1mask(i,j,1,el).lt.0.5) y(k)=vx(i,j,1,el)
            if(v2mask(i,j,1,el).lt.0.5) y(81+k)=vy(i,j,1,el)
            y(162+k)=pr(i,j,1,el)
c           Actual native unassembled BDF/AB load per local mass.
            tem(k,1)=alpha*y(k)-aa*bfx(i,j,1,el)/m
            tem(k,2)=alpha*y(81+k)-aa*bfy(i,j,1,el)/m
         enddo
         enddo
         delta=matmul(spat(:,:,ic),y)+matmul(cf(:,:,ic),c)
     $         +cg(:,ic)*gauge
         delta(1:81)=delta(1:81)+matmul(dm(:,:,ic),tem(:,1))
         delta(82:162)=delta(82:162)+matmul(dm(:,:,ic),tem(:,2))
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            m=bm1(i,j,1,el)
            if(v1mask(i,j,1,el).gt.0.5) then
               df=fac*aa**2*delta(k)
               du=max(du,abs(dt*df/m))
               nr=nr+df*df
               fr=fr+(aa**2*mn(k,ic)*tem(k,1))**2
               bfx(i,j,1,el)=bfx(i,j,1,el)+df
            endif
            if(v2mask(i,j,1,el).gt.0.5) then
               df=fac*aa**2*delta(81+k)
               du=max(du,abs(dt*df/m))
               nr=nr+df*df
               fr=fr+(aa**2*mn(k,ic)*tem(k,2))**2
               bfy(i,j,1,el)=bfy(i,j,1,el)+df
            endif
         enddo
         enddo
      enddo
      gm=glmax(du,1)
      nr=glsum(nr,1)
      fr=glsum(fr,1)
      if(nid.eq.0) then
         open(newunit=fu,file='SL_DEFECT_HISTORY.dat',
     $      status='unknown',position='append')
         write(fu,'(i10,1p6e24.15)') istep,time,fac,gm,
     $        sqrt(nr),sqrt(fr),gauge
         close(fu)
      endif
c     Fail visibly rather than silently clipping a destabilizing update.
      if(.not.ieee_is_finite(gm).or.
     $   .not.ieee_is_finite(nr).or.gm.gt.0.1d0) then
         if(nid.eq.0) write(6,*) 'SL FATAL defect step',istep,gm,nr
         call exitt
      endif
      return
      end
