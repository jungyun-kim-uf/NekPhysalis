c-----------------------------------------------------------------------
c Stage10M: scoped implicit cut stiffness and paired weak gradient.
c No direct field overwrite. All corrections before solver/inside matvec.
c Modes: 1 cut PPE; 2 + gradient; 3 + implicit cut vector Laplacian
c and matched explicit viscous predictor defect; 4 masked mass Schur.
      subroutine smx_phase(action,iph)
      integer action,iph,phase
      save phase
      data phase /0/
      if(action.eq.1) then
         phase=iph
      else
         iph=phase
      endif
      end
c-----------------------------------------------------------------------
      subroutine smx_init
      include 'SIZE'
      include 'TOTAL'
      integer mmode,mle(2),init,fu,ic,i,j,k,el,ct,ie
      real dkk(81,81,2),drr(81,81,2),dgg(162,81,2)
      real fwall(162,10,2),theta,xy(81,2),mn(81)
      real rref(81,10,2)
      real aa,xp,yp,zp,up,vp,wp,ox,oy,oz,rhop,err,m
      common /smx_i/ mmode,mle
      common /smx_ref/ rref
      common /smx_r/ dkk,drr,dgg,fwall,theta
      common /physalis_particle/ xp,yp,zp,up,vp,wp,
     $ ox,oy,oz,aa,rhop
      save init
      data init /0/
      if(init.eq.1) return
      if(lx1.ne.9.or.ly1.ne.9.or.lz1.ne.1.or.
     $ lx2.ne.9.or.ly2.ne.9.or..not.ifaxis.or.
     $ .not.ifsplit.or.ifstrs.or.if3d.or.ifmvbd.or.
     $ abs(aa-0.005d0).gt.1.d-12.or.
     $ abs(xp)+abs(yp)+abs(zp).gt.1.d-12.or.
     $ abs(up)+abs(vp)+abs(wp)+abs(ox)+abs(oy)+
     $ abs(oz).gt.1.d-12) then
         if(nid.eq.0) write(6,*) 'SMX FATAL geometry'
         call exitt
      endif
      open(newunit=fu,file='SMX_MATRIX.dat',status='old',
     $ action='read')
      read(fu,*) mmode,k,theta
      if(mmode.lt.1.or.mmode.gt.5.or.k.ne.2.or.
     $ theta.le.0.d0.or.theta.ge.1.d0) call exitt
      ct=0
      do ic=1,2
         read(fu,*) ie
         do i=1,81
            read(fu,*) xy(i,1),xy(i,2)
         enddo
         do i=1,81
            read(fu,*) mn(i)
         enddo
         do i=1,81
            read(fu,*) (dkk(i,j,ic),j=1,81)
         enddo
         do i=1,81
            read(fu,*) (drr(i,j,ic),j=1,81)
         enddo
         do i=1,162
            read(fu,*) (dgg(i,j,ic),j=1,81)
         enddo
         do i=1,162
            read(fu,*) (fwall(i,j,ic),j=1,10)
         enddo
         do i=1,81
            read(fu,*) (rref(i,j,ic),j=1,10)
         enddo
         mle(ic)=0
         do el=1,nelv
            if(lglel(el).eq.ie) mle(ic)=el
         enddo
         el=mle(ic)
         if(el.eq.0) cycle
         ct=ct+1
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            err=max(abs(xm1(i,j,1,el)/aa-xy(k,1)),
     $              abs(ym1(i,j,1,el)/aa-xy(k,2)))
            m=bm1(i,j,1,el)/aa**3
            if(err.gt.1.d-9.or.abs(m-mn(k)).gt.1.d-9*mn(k))
     $         call exitt
            if(abs(vtrans(i,j,1,el,1)-1.d0).gt.1.d-10.or.
     $        abs(vdiff(i,j,1,el,1)-1.d-4).gt.1.d-12)
     $         call exitt
         enddo
         enddo
      enddo
      close(fu)
      ct=iglsum(ct,1)
      if(ct.ne.2) call exitt
      if(nid.eq.0) write(6,*) 'SMX INIT mode/cut',mmode,ct,theta
      init=1
      end
c-----------------------------------------------------------------------
c Add physical gradient difference to unassembled weak gradient.
      subroutine smx_grad(gx,gy,p)
      include 'SIZE'
      real gx(9,9,1,*),gy(9,9,1,*),p(9,9,1,*)
      integer mmode,mle(2),ic,i,j,k,el
      real dkk(81,81,2),drr(81,81,2),dgg(162,81,2)
      real fwall(162,10,2),theta,y(81),z(162)
      common /smx_i/ mmode,mle
      common /smx_r/ dkk,drr,dgg,fwall,theta
      do ic=1,2
         el=mle(ic)
         if(el.eq.0) cycle
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            y(k)=p(i,j,1,el)
         enddo
         enddo
         z=0.005d0**2*matmul(dgg(:,:,ic),y)
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            gx(i,j,1,el)=gx(i,j,1,el)+z(k)
            gy(i,j,1,el)=gy(i,j,1,el)+z(81+k)
         enddo
         enddo
      enddo
      end
c-----------------------------------------------------------------------
c Add exact transpose of gradient difference to scalar weak volume.
      subroutine smx_gradt(r,gx,gy)
      include 'SIZE'
      real r(9,9,1,*),gx(9,9,1,*),gy(9,9,1,*)
      integer mmode,mle(2),ic,i,j,k,el
      real dkk(81,81,2),drr(81,81,2),dgg(162,81,2)
      real fwall(162,10,2),theta,y(162),z(81)
      common /smx_i/ mmode,mle
      common /smx_r/ dkk,drr,dgg,fwall,theta
      do ic=1,2
         el=mle(ic)
         if(el.eq.0) cycle
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            y(k)=gx(i,j,1,el)
            y(81+k)=gy(i,j,1,el)
         enddo
         enddo
         z=0.005d0**2*matmul(transpose(dgg(:,:,ic)),y)
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            r(i,j,1,el)=r(i,j,1,el)+z(k)
         enddo
         enddo
      enddo
      end
c-----------------------------------------------------------------------
c M4: S=G_f^T M_N^-1 P_v G_f. Uses actual shared assembly and masks.
c Returns element-local rows; caller does pressure DSSUM exactly once.
      subroutine smx_schur(out,p)
      include 'SIZE'
      include 'TOTAL'
      integer nn,n
      parameter(nn=lx1*ly1*lz1*lelv)
      real out(nn),p(nn),gx(nn),gy(nn),gz(nn),ry(nn)
      save gx,gy,gz,ry
      n=lx1*ly1*lz1*nelv
      call opgrad(gx,gy,gz,p)
      call smx_grad(gx,gy,p)
      call rzero(gz,n)
      call opdssum(gx,gy,gz)
      call col2(gx,binvm1,n)
      call col2(gy,binvm1,n)
      call col2(gx,v1mask,n)
      call col2(gy,v2mask,n)
      call cdtp(out,gx,rxm1,sxm1,txm1,1)
      call cdtp(ry,gy,rym1,sym1,tym1,1)
      call add2(out,ry,n)
      call smx_gradt(out,gx,gy)
      end
c-----------------------------------------------------------------------
c Called at end of native AXHELM. Scope only PLAN4 pressure/velocity.
c Native preconditioners are retained. No change outside scope.
      subroutine smx_ax_delta(out,x,h1,h2,imsh,isd)
      include 'SIZE'
      include 'TOTAL'
      integer nn,n,iph,imsh,isd
      parameter(nn=lx1*ly1*lz1*lelv)
      real out(9,9,1,*),x(9,9,1,*)
      real h1(9,9,1,*),h2(9,9,1,*),sch(nn)
      save sch
      integer mmode,mle(2),ic,i,j,k,el
      real dkk(81,81,2),drr(81,81,2),dgg(162,81,2)
      real fwall(162,10,2),theta,y(81),z(81),scale
      common /smx_i/ mmode,mle
      common /smx_r/ dkk,drr,dgg,fwall,theta
      call smx_phase(0,iph)
      if(iph.eq.0) return
      if(iph.eq.2.and.mmode.ne.3) return
      if(imsh.ne.1.or.isd.lt.1.or.isd.gt.2) call exitt
      if(iph.eq.1.and.isd.ne.1) call exitt
      do ic=1,2
         el=mle(ic)
         if(el.eq.0) cycle
         scale=0.005d0*h1(1,1,1,el)
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            y(k)=x(i,j,1,el)
            if(iph.eq.1) then
               if(abs(h1(i,j,1,el)-1.d0).gt.1.d-10.or.
     $            abs(h2(i,j,1,el)).gt.1.d-10) call exitt
            else
               if(abs(h1(i,j,1,el)-1.d-4).gt.1.d-12)
     $            call exitt
            endif
         enddo
         enddo
         z=scale*matmul(dkk(:,:,ic),y)
         if(iph.eq.2.and.isd.eq.2)
     $      z=z+scale*matmul(drr(:,:,ic),y)
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            out(i,j,1,el)=out(i,j,1,el)+z(k)
         enddo
         enddo
      enddo
      if(iph.eq.1.and.mmode.ge.4) then
         n=lx1*ly1*lz1*nelv
         call smx_schur(sch,x)
         call cmult(out,theta,n)
         call add2s2(out,sch,1.d0-theta,n)
      endif
      end
c-----------------------------------------------------------------------
c M3: same implicit viscous difference and analytical sphere flux
c in pressure predictor and velocity residual. Native curl-curl remains
c the baseline predictor; this is a paired DIFFERENCE, not exact H Schur.
      subroutine smx_visc(gx,gy,where)
      include 'SIZE'
      include 'TOTAL'
      integer where,mmode,mle(2),ic,i,j,k,el
      real gx(9,9,1,*),gy(9,9,1,*)
      real dkk(81,81,2),drr(81,81,2),dgg(162,81,2)
      real fwall(162,10,2),theta,coef(10),x(81),y(81)
      real z(162),s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /smx_i/ mmode,mle
      common /smx_r/ dkk,drr,dgg,fwall,theta
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      if(mmode.ne.3) return
      do i=1,5
         coef(2*i-1)=s35p8(i)
         coef(2*i)=s35f8(i)
      enddo
      do ic=1,2
         el=mle(ic)
         if(el.eq.0) cycle
         z=0.005d0**2*matmul(fwall(:,:,ic),coef)
         if(where.eq.1) then
            do i=1,9
            do j=1,9
               k=(i-1)*9+j
               x(k)=vx_e(i,j,1,el)
               y(k)=vy_e(i,j,1,el)
               if(v1mask(i,j,1,el).lt.0.5)
     $            x(k)=vx(i,j,1,el)
               if(v2mask(i,j,1,el).lt.0.5)
     $            y(k)=vy(i,j,1,el)
            enddo
            enddo
            z(1:81)=z(1:81)+0.005d0*1.d-4*
     $                   matmul(dkk(:,:,ic),x)
            z(82:162)=z(82:162)+0.005d0*1.d-4*
     $                   matmul(dkk(:,:,ic)+drr(:,:,ic),y)
         endif
c        Pressure predictor: add to viscous load (later subtracted).
c        Velocity residual: only subtract analytical flux, since
c        implicit operator already includes the stiffness difference.
         if(where.eq.2) z=-z
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            gx(i,j,1,el)=gx(i,j,1,el)+z(k)
            gy(i,j,1,el)=gy(i,j,1,el)+z(81+k)
         enddo
         enddo
      enddo
      end
c-----------------------------------------------------------------------
c PPE volume difference for modes 1-3. Mode 4 builds its own RHS.
c Physical sphere normal velocity target is zero; original external CBC
c terms and native QTL/ORTHO remain unchanged.
      subroutine smx_prhs(r,ax0,ay0)
      include 'SIZE'
      include 'TOTAL'
      integer nn,n,i,mmode,mle(2),fu
      parameter(nn=lx1*ly1*lz1*lelv)
      real r(nn),ax0(nn),ay0(nn)
      real mx_work(nn)
      save mx_work
      real dkk(81,81,2),drr(81,81,2),dgg(162,81,2)
      real fwall(162,10,2),theta,dv,mag
      common /smx_i/ mmode,mle
      common /smx_r/ dkk,drr,dgg,fwall,theta
      if(mmode.ge.4) return
      n=lx1*ly1*lz1*nelv
      call rzero(mx_work,n)
      call smx_gradt(mx_work,ax0,ay0)
      call add2(r,mx_work,n)
      mag=glamax(mx_work,n)
      if(nid.eq.0) then
         open(newunit=fu,file='SMX_RHS_HISTORY.dat',
     $     status='unknown',position='append')
         write(fu,'(i10,1p3e24.15)') istep,time,mag,theta
         close(fu)
      endif
      end
c-----------------------------------------------------------------------
      subroutine smx_momentum_gradient(gx,gy,p)
      include 'SIZE'
      real gx(*),gy(*),p(*)
      integer mmode,mle(2)
      common /smx_i/ mmode,mle
      if(mmode.ge.2) call smx_grad(gx,gy,p)
      end
c-----------------------------------------------------------------------
c Mode 4: pressure INCREMENT RHS from actual tentative Helmholtz
c momentum solve at lifted pressure. Never writes vx,vy,pr or histories.
c The second (normal PLAN4) momentum solve uses corrected pressure.
c Native H in velocity, mass Schur approximation plus K_f regularizer.
      subroutine smx_predictor(respr)
      include 'SIZE'
      include 'TOTAL'
      integer nn,n,mmode,mle(2),fu
      parameter(nn=lx1*ly1*lz1*lelv)
      real respr(lx1*ly1*lz1,lelv)
      real mx_r1(nn),mx_r2(nn),mx_r3(nn)
      real mx_u1(nn),mx_u2(nn),mx_u3(nn)
      real mx_h1(nn),mx_h2(nn),mx_tmp(nn)
      real bdt,mag
      real dkk(81,81,2),drr(81,81,2),dgg(162,81,2)
      real fwall(162,10,2),theta
      common /smx_i/ mmode,mle
      common /smx_r/ dkk,drr,dgg,fwall,theta
      save mx_r1,mx_r2,mx_r3,mx_u1,mx_u2,mx_u3
      save mx_h1,mx_h2,mx_tmp
      if(mmode.lt.4) return
      n=lx1*ly1*lz1*nelv
      if(glamax(qtl,n).gt.1.d-12) then
         if(nid.eq.0) write(6,*) 'SMX FATAL QTL nonzero'
         call exitt
      endif
      call smx_phase(1,2)
      call cresvsp(mx_r1,mx_r2,mx_r3,mx_h1,mx_h2)
      call ophinv(mx_u1,mx_u2,mx_u3,mx_r1,mx_r2,mx_r3,
     $            mx_h1,mx_h2,tolhv,nmxv)
      call add2(mx_u1,vx,n)
      call add2(mx_u2,vy,n)
      call smx_phase(1,1)
c     Pressure tests use weak gradient transpose on actual provisional u.
      call cdtp(respr,mx_u1,rxm1,sxm1,txm1,1)
      call cdtp(mx_tmp,mx_u2,rym1,sym1,tym1,1)
      call add2(respr,mx_tmp,n)
      call smx_gradt(respr,mx_u1,mx_u2)
c     Boundary of the fluid domain: external actual provisional flux.
c     Internal E and periodic P are assembled, not boundary fluxes.
c     Sphere flux target from the original stationary Lamb solution = 0.
      call smx_outer_flux(respr,mx_u1,mx_u2)
      if(mmode.eq.5) call smx_ref_sub(respr)
      bdt=bd(1)/dt
      call cmult(respr,bdt,n)
      call ortho(respr)
      mag=glamax(respr,n)
      if(nid.eq.0) then
         open(newunit=fu,file='SMX_RHS_HISTORY.dat',
     $        status='unknown',position='append')
         write(fu,'(i10,1p3e24.15)') istep,time,mag,theta
         close(fu)
      endif
      end
c-----------------------------------------------------------------------
c Subtract actual external flux on physical boundary faces.
      subroutine smx_outer_flux(respr,ux,uy)
      include 'SIZE'
      include 'TOTAL'
      real respr(81,*),ux(81,*),uy(81,*)
      real mx_face1(81),mx_face2(81)
      integer e,iface
      character*3 mx_cb
      do e=1,nelv
         do iface=1,4
            mx_cb=cbc(iface,e,1)
            if(mx_cb.eq.'E  '.or.mx_cb.eq.'P  '.or.
     $         mx_cb.eq.'p  ') cycle
            call rzero(mx_face1,81)
            call rzero(mx_face2,81)
            call faccl3(mx_face1,ux(1,e),unx(1,1,iface,e),
     $                  iface)
            call faccl3(mx_face2,uy(1,e),uny(1,1,iface,e),
     $                  iface)
            call add2(mx_face1,mx_face2,81)
            call faccl2(mx_face1,area(1,1,iface,e),iface)
            call sub2(respr(1,e),mx_face1,81)
         enddo
      enddo
      end
c-----------------------------------------------------------------------
c M5: subtract only the independently generated analytic-interpolant
c weak continuity defect, not a fitted actual mature-state residual.
      subroutine smx_ref_sub(r)
      include 'SIZE'
      real r(9,9,1,*),rref(81,10,2),co(10),refval(81)
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      integer mmode,mle(2),ic,e,i,j,k
      common /smx_i/ mmode,mle
      common /smx_ref/ rref
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      do i=1,5
         co(2*i-1)=s35p8(i)
         co(2*i)=s35f8(i)
      enddo
      do ic=1,2
         e=mle(ic)
         if(e.eq.0) cycle
         refval=0.005d0**2*matmul(rref(:,:,ic),co)
         do i=1,9
         do j=1,9
            k=(i-1)*9+j
            r(i,j,1,e)=r(i,j,1,e)-refval(k)
         enddo
         enddo
      enddo
      end
c-----------------------------------------------------------------------
c Sparse final-state audit. Distinguishes native weak zero-flux test,
c hybrid physical cut weak zero-flux test, and analytic-defect target.
c All use actual pressure-free rows and native assembled mass dual norm.
c Momentum is re-evaluated with actual final fields, the SAME modified
c operator and actual BDF/AB load; no solve or field overwrite.
      subroutine smx_post_check
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer nn,n,mmode,mle(2),i,fu
      parameter(nn=lx1*ly1*lz1*lelv)
      real mx_a(nn),mx_b(nn),mx_c(nn)
      real mx_r1(nn),mx_r2(nn),mx_r3(nn),mx_h1(nn),mx_h2(nn)
      real base(nn),mark(nn),sel(nn),tar(nn),rhs(nn),wk(nn)
      real sum0,sum1,sum2,sum3,den,wt,mm,err0,err1,err2,errm
      common /sm_work/ base,mark,sel,tar,rhs,wk
      common /smx_i/ mmode,mle
      save mx_a,mx_b,mx_c,mx_r1,mx_r2,mx_r3,mx_h1,mx_h2
      if(istep.gt.3.and.mod(istep,100).ne.0) return
      n=lx1*ly1*lz1*nelv
      call cdtp(mx_a,vx,rxm1,sxm1,txm1,1)
      call cdtp(mx_b,vy,rym1,sym1,tym1,1)
      call add2(mx_a,mx_b,n)
      call smx_outer_flux(mx_a,vx,vy)
      call copy(mx_b,mx_a,n)
      call smx_gradt(mx_b,vx,vy)
      call copy(mx_c,mx_b,n)
      if(mmode.eq.5) call smx_ref_sub(mx_c)
      call dssum(mx_a,lx1,ly1,lz1)
      call dssum(mx_b,lx1,ly1,lz1)
      call dssum(mx_c,lx1,ly1,lz1)
      sum0=0.d0
      sum1=0.d0
      sum2=0.d0
      den=0.d0
      do i=1,n
         if(mark(i).gt.0.5.or.pmask(i,1,1,1).lt.0.5) cycle
         wt=vmult(i,1,1,1)
         mm=binvm1(i,1,1,1)
         sum0=sum0+wt*mm*mx_a(i)**2
         sum1=sum1+wt*mm*mx_b(i)**2
         sum2=sum2+wt*mm*mx_c(i)**2
         den=den+wt/mm
      enddo
      den=glsum(den,1)
      if(den.le.0.d0) call exitt
      err0=sqrt(max(0.d0,glsum(sum0,1)/den))
      err1=sqrt(max(0.d0,glsum(sum1,1)/den))
      err2=sqrt(max(0.d0,glsum(sum2,1)/den))
      call smx_phase(1,2)
      call cresvsp(mx_r1,mx_r2,mx_r3,mx_h1,mx_h2)
      call smx_phase(1,0)
      call rzero(mx_r3,n)
      call opdssum(mx_r1,mx_r2,mx_r3)
      call col2(mx_r1,v1mask,n)
      call col2(mx_r2,v2mask,n)
      sum3=glsc3(mx_r1,mx_r1,vmult,n)+
     $     glsc3(mx_r2,mx_r2,vmult,n)
      errm=sqrt(max(0.d0,sum3/volvm1))
      if(nid.eq.0) then
         open(newunit=fu,file='SMX_POST_HISTORY.dat',
     $        status='unknown',position='append')
         write(fu,'(i10,1p5e24.15)') istep,time,
     $        err0,err1,err2,errm
         close(fu)
      endif
      if(.not.ieee_is_finite(err0).or.
     $   .not.ieee_is_finite(err1).or.
     $   .not.ieee_is_finite(err2).or.
     $   .not.ieee_is_finite(errm)) call exitt
      end
