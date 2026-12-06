c     Stage10V. All runtime data from verified 9R geometry/fields.
c     No BF data, new pressure pins, body force or post-solve writes.
      subroutine vv_update(vv_beta)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer vv_nr,vv_ns,vv_nc,vv_nf,vv_no,vv_start,vv_mode
      parameter(vv_nr=33,vv_ns=3104,vv_nc=23)
      parameter(vv_nf=10*vv_nr,vv_no=20+2*vv_nc)
      parameter(vv_start=VVSTART,vv_mode=VVMODE)
      real vv_map(vv_no,vv_nf),vv_cz(vv_nc),vv_cr(vv_nc)
      real vv_raw(vv_no),vv_commit(vv_no)
      common /vv_state/ vv_raw,vv_commit,vv_cz,vv_cr
      real vv_frozen(vv_nf),vv_expect(10),vv_have(10)
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      integer vv_ir(vv_ns),vv_owner(vv_ns)
      real vv_z(vv_ns),vv_r(vv_ns),vv_mu(vv_ns)
      real vv_pr(5,vv_ns),vv_pt(5,vv_ns)
      real vv_wx(lx1,vv_ns),vv_wy(ly1,vv_ns)
      real vv_dx(lx1,vv_ns),vv_dy(ly1,vv_ns)
      real vv_prev(2,vv_ns),vv_prev2(2,vv_ns)
      real vv_count(vv_ns),vv_work(vv_ns)
      real vv_cv(vv_nf),vv_tv(vv_nf),vv_force(vv_nf)
      real vv_xn(lx1),vv_yn(ly1),vv_beta
      real vv_uz,vv_ur,vv_zz,vv_zr,vv_rz,vv_rr
      real vv_a,vv_b,vv_c,vv_d,vv_w,vv_x,vv_y
      real vv_st,vv_az,vv_ar,vv_tz,vv_tr,vv_m
      real vv_fs,vv_ncv,vv_ntv,vv_timeprev
      integer vv_i,vv_j,vv_k,vv_e,vv_n,vv_h,vv_l
      integer vv_unit,vv_last,vv_io
      integer vv_n1,vv_n2,vv_n3,vv_n4
      logical vv_init
      save vv_map,vv_frozen,vv_ir,vv_owner,vv_z,vv_r,vv_mu
      save vv_expect
      save vv_pr,vv_pt,vv_wx,vv_wy,vv_dx,vv_dy
      save vv_prev,vv_prev2,vv_last,vv_init,vv_timeprev
      data vv_init /.false./,vv_last /-999/
      if (istep.lt.vv_start-2) return
      if (.not.vv_init) then
         if (istep.ne.vv_start-2.or.lx1.ne.9.or.
     $       ly1.ne.9.or.ldim.ne.2.or..not.ifaxis) call exitt
         if (abs(dt-2.d-5).gt.1.d-12.or.
     $       abs(param(1)-1.d0).gt.1.d-10.or.
     $       abs(abs(param(2))-1.d-4).gt.1.d-12) call exitt
         open(newunit=vv_unit,file='vv_tables.dat',
     $        status='old',iostat=vv_io)
         if (vv_io.ne.0) call exitt
         read(vv_unit,*) vv_n1,vv_n2,vv_n3,vv_n4
         if (vv_n1.ne.vv_nr.or.vv_n2.ne.vv_ns.or.
     $       vv_n3.ne.vv_nc.or.vv_n4.ne.vv_no) call exitt
         do vv_k=1,vv_ns
            read(vv_unit,*) vv_ir(vv_k),vv_z(vv_k),
     $           vv_r(vv_k),vv_mu(vv_k),
     $           (vv_pr(vv_n,vv_k),vv_n=1,5),
     $           (vv_pt(vv_n,vv_k),vv_n=1,5)
         enddo
         do vv_k=1,vv_nc
            read(vv_unit,*) vv_cz(vv_k),vv_cr(vv_k)
         enddo
         do vv_k=1,vv_no
            read(vv_unit,*) (vv_map(vv_k,vv_j),vv_j=1,vv_nf)
         enddo
         read(vv_unit,*) (vv_frozen(vv_j),vv_j=1,vv_nf)
         close(vv_unit)
         open(newunit=vv_unit,file='vv_precheck.dat',
     $        status='old',iostat=vv_io)
         if (vv_io.ne.0) call exitt
         read(vv_unit,*) vv_expect
         close(vv_unit)
         call rzero(vv_raw,vv_no)
         call rzero(vv_commit,vv_no)
         call rzero(vv_prev,2*vv_ns)
         call rzero(vv_prev2,2*vv_ns)
         call rzero(vv_count,vv_ns)
         call izero(vv_owner,vv_ns)
         do vv_k=1,vv_ns
            do vv_e=1,nelv
               vv_a=xm1(1,1,1,vv_e)
               vv_b=xm1(lx1,1,1,vv_e)
               vv_c=ym1(1,1,1,vv_e)
               vv_d=ym1(1,ly1,1,vv_e)
               if (vv_z(vv_k).lt.vv_a-1.d-12.or.
     $             vv_z(vv_k).gt.vv_b+1.d-12.or.
     $             vv_r(vv_k).lt.vv_c-1.d-12.or.
     $             vv_r(vv_k).gt.vv_d+1.d-12) cycle
               vv_count(vv_k)=vv_count(vv_k)+1.d0
               vv_owner(vv_k)=vv_e
               if (abs(vv_b-vv_a-0.005d0).gt.1.d-10.or.
     $             abs(vv_d-vv_c-0.005d0).gt.1.d-10)
     $             call exitt
               do vv_i=1,lx1
                  vv_xn(vv_i)=xm1(vv_i,1,1,vv_e)
               enddo
               do vv_j=1,ly1
                  vv_yn(vv_j)=ym1(1,vv_j,1,vv_e)
               enddo
               do vv_j=1,ly1
               do vv_i=1,lx1
                  if (abs(xm1(vv_i,vv_j,1,vv_e)-
     $              vv_xn(vv_i)).gt.1.d-10.or.
     $              abs(ym1(vv_i,vv_j,1,vv_e)-
     $              vv_yn(vv_j)).gt.1.d-10) call exitt
               enddo
               enddo
               call es_lagrange(lx1,vv_xn,vv_z(vv_k),
     $              vv_wx(1,vv_k),vv_dx(1,vv_k))
               call es_lagrange(ly1,vv_yn,vv_r(vv_k),
     $              vv_wy(1,vv_k),vv_dy(1,vv_k))
            enddo
         enddo
         call gop(vv_count,vv_work,'+  ',vv_ns)
         do vv_k=1,vv_ns
            if (abs(vv_count(vv_k)-1.d0).gt.1.d-12)
     $          call exitt
         enddo
         vv_init=.true.
         if (nid.eq.0) write(6,*)
     $      'VV verified sample ownership',vv_ns
      else
         if (istep.ne.vv_last+1.or.
     $       abs(time-vv_timeprev-dt).gt.1.d-10) then
            if (nid.eq.0) write(6,*)
     $         'VV FATAL sample time/phase',istep,vv_last
            call exitt
         endif
      endif
      if (istep.eq.vv_start) then
         do vv_n=1,5
            vv_have(2*vv_n-1)=s35p8(vv_n)
            vv_have(2*vv_n)=s35f8(vv_n)
         enddo
         vv_w=sqrt(sum((vv_have-vv_expect)**2))/
     $        max(1.d0,sqrt(sum(vv_expect**2)))
         if (nid.eq.0) write(6,*) 'VV preactivation check',vv_w
         if (.not.ieee_is_finite(vv_w).or.vv_w.gt.1.d-8)
     $       call exitt
      endif
      vv_last=istep
      vv_timeprev=time
      call rzero(vv_cv,vv_nf)
      call rzero(vv_tv,vv_nf)
c     Same post-solve numerical field as original coefficient extraction.
c     Native polynomial derivatives; no dealiased AB equivalence claimed.
      vv_fs=0.005d0**2/1.d-4
      do vv_k=1,vv_ns
         vv_e=vv_owner(vv_k)
         if (vv_e.eq.0) cycle
         vv_uz=0.d0
         vv_ur=0.d0
         vv_zz=0.d0
         vv_zr=0.d0
         vv_rz=0.d0
         vv_rr=0.d0
         do vv_j=1,ly1
         do vv_i=1,lx1
            vv_x=vx(vv_i,vv_j,1,vv_e)
            vv_y=vy(vv_i,vv_j,1,vv_e)
            vv_w=vv_wx(vv_i,vv_k)*vv_wy(vv_j,vv_k)
            vv_uz=vv_uz+vv_w*vv_x
            vv_ur=vv_ur+vv_w*vv_y
            vv_w=vv_dx(vv_i,vv_k)*vv_wy(vv_j,vv_k)
            vv_zz=vv_zz+vv_w*vv_x
            vv_rz=vv_rz+vv_w*vv_y
            vv_w=vv_wx(vv_i,vv_k)*vv_dy(vv_j,vv_k)
            vv_zr=vv_zr+vv_w*vv_x
            vv_rr=vv_rr+vv_w*vv_y
         enddo
         enddo
         vv_az=vv_uz*vv_zz+vv_ur*vv_zr
         vv_ar=vv_uz*vv_rz+vv_ur*vv_rr
         vv_tz=0.d0
         vv_tr=0.d0
         if (istep.ge.vv_start) then
            vv_tz=(3.d0*vv_uz-4.d0*vv_prev(1,vv_k)+
     $             vv_prev2(1,vv_k))/(2.d0*dt)
            vv_tr=(3.d0*vv_ur-4.d0*vv_prev(2,vv_k)+
     $             vv_prev2(2,vv_k))/(2.d0*dt)
         endif
         vv_prev2(:,vv_k)=vv_prev(:,vv_k)
         vv_prev(1,vv_k)=vv_uz
         vv_prev(2,vv_k)=vv_ur
         vv_m=vv_mu(vv_k)
         vv_st=sqrt(max(0.d0,1.d0-vv_m*vv_m))
         do vv_n=1,5
            vv_h=10*(vv_ir(vv_k)-1)+2*vv_n-1
            vv_cv(vv_h)=vv_cv(vv_h)+vv_fs*vv_pr(vv_n,vv_k)*
     $                   (vv_m*vv_az+vv_st*vv_ar)
            vv_cv(vv_h+1)=vv_cv(vv_h+1)+
     $          vv_fs*vv_pt(vv_n,vv_k)*(-vv_st*vv_az+vv_m*vv_ar)
            vv_tv(vv_h)=vv_tv(vv_h)+vv_fs*vv_pr(vv_n,vv_k)*
     $                   (vv_m*vv_tz+vv_st*vv_tr)
            vv_tv(vv_h+1)=vv_tv(vv_h+1)+
     $          vv_fs*vv_pt(vv_n,vv_k)*(-vv_st*vv_tz+vv_m*vv_tr)
         enddo
      enddo
      call gop(vv_cv,vv_work,'+  ',vv_nf)
      call gop(vv_tv,vv_work,'+  ',vv_nf)
      if (istep.lt.vv_start) return
      if (vv_mode.eq.1) then
         vv_force=vv_frozen
      else if (vv_mode.eq.2) then
         vv_force=vv_cv
      else
         vv_force=vv_cv+vv_tv
      endif
      vv_raw=matmul(vv_map,vv_force)
      if (.not.all(ieee_is_finite(vv_raw))) call exitt
c     Catastrophic-source guard, NOT a clipped or tuned correction.
      if (maxval(abs(vv_raw(21:vv_no))).gt.0.5d0.or.
     $    maxval(abs(vv_raw(1:20))).gt.1.d3) then
         if (nid.eq.0) write(6,*) 'VV FATAL source amplification',
     $          istep,maxval(abs(vv_raw))
         call exitt
      endif
c     Same relaxation and same phase as the homogeneous coefficient.
      vv_commit=(1.d0-vv_beta)*vv_commit+vv_beta*vv_raw
      vv_ncv=sqrt(sum(vv_cv**2))
      vv_ntv=sqrt(sum(vv_tv**2))
      if (nid.eq.0) then
         open(newunit=vv_unit,file='vv_history.dat',
     $        status='unknown',position='append')
         write(vv_unit,'(I9,1x,1p135e25.16)')
     $     istep,time,vv_ncv,vv_ntv,vv_raw,vv_commit
         close(vv_unit)
         if (mod(istep,100).eq.0.or.lastep.eq.1.or.
     $       istep.eq.vv_start) then
            open(newunit=vv_unit,file='vv_force.dat',
     $           status='unknown',position='append')
            do vv_l=1,vv_nr
               vv_h=10*(vv_l-1)
               write(vv_unit,'(2I9,1p20e25.16)')
     $           istep,vv_l,(vv_cv(vv_h+vv_n),vv_n=1,10),
     $                        (vv_tv(vv_h+vv_n),vv_n=1,10)
            enddo
            close(vv_unit)
         endif
      endif
      return
      end

      subroutine vv_subtract_shell(vv_n,vv_mu,vv_uz,vv_ur,vv_p)
      include 'SIZE'
      include 'TOTAL'
      integer vv_no,vv_nc,vv_start
      parameter(vv_nc=23,vv_no=20+2*vv_nc,vv_start=VVSTART)
      real vv_raw(vv_no),vv_commit(vv_no)
      real vv_cz(vv_nc),vv_cr(vv_nc)
      common /vv_state/ vv_raw,vv_commit,vv_cz,vv_cr
      integer vv_n,vv_i,vv_j,vv_h
      real vv_mu(vv_n),vv_uz(vv_n),vv_ur(vv_n),vv_p(vv_n)
      real vv_y,vv_d,vv_s,vv_u,vv_v,vv_q
      if (istep.lt.vv_start) return
      do vv_i=1,vv_n
         vv_u=0.d0
         vv_v=0.d0
         vv_q=0.d0
         do vv_j=1,5
            call s35ad_y0(vv_j,vv_mu(vv_i),vv_y,vv_d)
            vv_h=4*(vv_j-1)
            vv_u=vv_u+vv_y*vv_raw(vv_h+1)
            vv_v=vv_v+vv_d*vv_raw(vv_h+2)
            vv_q=vv_q+vv_y*vv_raw(vv_h+4)
         enddo
         vv_s=sqrt(max(0.d0,1.d0-vv_mu(vv_i)**2))
         vv_uz(vv_i)=vv_uz(vv_i)-vv_mu(vv_i)*vv_u+vv_s*vv_v
         vv_ur(vv_i)=vv_ur(vv_i)-vv_s*vv_u-vv_mu(vv_i)*vv_v
         vv_p(vv_i)=vv_p(vv_i)-0.02d0*vv_q
      enddo
      return
      end

      subroutine vv_apply_cage
      include 'SIZE'
      include 'TOTAL'
      integer vv_no,vv_nc,vv_start
      parameter(vv_nc=23,vv_no=20+2*vv_nc,vv_start=VVSTART)
      real vv_raw(vv_no),vv_commit(vv_no)
      real vv_cz(vv_nc),vv_cr(vv_nc)
      common /vv_state/ vv_raw,vv_commit,vv_cz,vv_cr
      integer mi(lx1,ly1,lz1,lelv),mc(lx1,ly1,lz1,lelv)
      real ub(lx1,ly1,lz1,lelv),vb(lx1,ly1,lz1,lelv)
      real wb(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mi,mc
      common /physalis_bc_u/ ub,vb,wb
      integer vv_e,vv_i,vv_j,vv_k,vv_hit,vv_h,vv_cnt
      if (istep.lt.vv_start) return
      vv_cnt=0
      do vv_e=1,nelv
      do vv_j=1,ly1
      do vv_i=1,lx1
         if (mc(vv_i,vv_j,1,vv_e).ne.1) cycle
         vv_hit=0
         do vv_k=1,vv_nc
            if (abs(xm1(vv_i,vv_j,1,vv_e)-vv_cz(vv_k))
     $          .lt.1.d-10.and.
     $          abs(ym1(vv_i,vv_j,1,vv_e)-vv_cr(vv_k))
     $          .lt.1.d-10) vv_hit=vv_k
         enddo
         if (vv_hit.eq.0) then
            write(6,*) 'VV FATAL unexpected cage coordinate',
     $       xm1(vv_i,vv_j,1,vv_e),ym1(vv_i,vv_j,1,vv_e)
            call exitt
         endif
         vv_h=20+2*(vv_hit-1)
         ub(vv_i,vv_j,1,vv_e)=ub(vv_i,vv_j,1,vv_e)+
     $                        vv_commit(vv_h+1)
         vb(vv_i,vv_j,1,vv_e)=vb(vv_i,vv_j,1,vv_e)+
     $                        vv_commit(vv_h+2)
         if (abs(ym1(vv_i,vv_j,1,vv_e)).lt.1.d-12)
     $       vb(vv_i,vv_j,1,vv_e)=0.d0
         vv_cnt=vv_cnt+1
      enddo
      enddo
      enddo
      vv_cnt=iglsum(vv_cnt,1)
      if (vv_cnt.ne.36) then
         if (nid.eq.0) write(6,*) 'VV FATAL cage count',vv_cnt
         call exitt
      endif
      return
      end
