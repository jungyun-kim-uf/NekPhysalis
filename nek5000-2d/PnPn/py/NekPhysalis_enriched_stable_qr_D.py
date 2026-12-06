#!/usr/bin/env python3
"""Stage 2C-7D: stable quadrature square-root evaluation and PC audit.

Run from Stage 1 directory; uses immutable ENRICHED_GLOBAL_SOLVER inputs.
Same weak forms, quadrature order, Lamb, and governing DOFs. QR action
is algebraically equivalent, not bitwise identical to the dense matrices.
Zero-step diagnostics only. Requires numpy and scipy.
"""
import argparse, hashlib, json, re, shutil, subprocess, tarfile
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss, legvander, Legendre

IDS=(71,72,73,74,231,232,233,234)
A=.005

FORTRAN = r"""
      subroutine userchk
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_i,gs_e,gs_j,gs_k,gs_mode,gs_n,gs_np
      integer gs_it,gs_ok,gs_pit,gs_pok,gs_diagok,gs_diagit
      integer gs_c,gs_gauge,gs_count,gs_ios
      real gs_x(49,lelv,2),gs_b(49,lelv,2)
      real gs_y(49,lelv,2),gs_z(49,lelv,2)
      real gs_ref(49,lelv,2),gs_pre(49,lelv,2)
      real gs_cor(49,lelv,2),gs_t(49,lelv,2)
      real gs_p(25,lelv),gs_pr(25,lelv),gs_dv(25,lelv)
      real gs_rhs(25,lelv),gs_target(25,lelv)
      real gs_d0(25,lelv),gs_d1(25,lelv)
      real gs_a,gs_r,gs_s,gs_l,gs_hr,gs_gr,gs_dr
      real gs_hhi,gs_ghi,gs_dhi,gs_adj,gs_null,gs_comp
      real gs_native_null,gs_null_defect,gs_flux_eval,gs_bflux
      real gs_flux_defect
      real gs_res,gs_vres,gs_err,gs_perr,gs_pres
      real gs_dres,gs_mres,gs_flux,gs_herr,gs_pnorm
      real gs_hres,gs_diagres,gs_vdot,gs_pdot,gs_vmax
      real gs_l2err
      real gs_time0,gs_elapsed
      real*8 dnekclock
      logical gs_done
      save gs_done,gs_x,gs_b,gs_y,gs_z,gs_ref,gs_pre
      save gs_cor,gs_t,gs_p,gs_pr,gs_dv,gs_rhs,gs_target
      save gs_d0,gs_d1
      data gs_done /.false./
      if (gs_done) return
      gs_done=.true.
      if (lx1.ne.7.or.ly1.ne.7.or.lz1.ne.1.or.lx2.ne.5
     $ .or.ly2.ne.5.or..not.ifaxis.or.ifsplit.or.ifstrs)
     $ call exitt
      if (abs(time-0.8d0).gt.1.d-9.or.np.ne.8) call exitt
      ifield=1
      gs_n=49*nelv
      gs_np=25*nelv
      gs_time0=dnekclock()
      call gs_init
c Probe identity on same homogeneous physical masks.
      do gs_mode=1,2
      do gs_e=1,nelv
      do gs_i=1,49
      gs_a=xm1(mod(gs_i-1,7)+1,(gs_i-1)/7+1,1,gs_e)
     $ /0.005d0
      gs_r=ym1(mod(gs_i-1,7)+1,(gs_i-1)/7+1,1,gs_e)
     $ /0.005d0
      if (gs_mode.eq.1) then
      gs_x(gs_i,gs_e,1)=1.d0+0.13d0*gs_a+0.07d0*gs_r**2
      gs_x(gs_i,gs_e,2)=0.2d0*gs_r+0.03d0*gs_a*gs_r
      else
      gs_x(gs_i,gs_e,1)=sin(7.d0*gs_a)*cos(4.d0*gs_r)
      gs_x(gs_i,gs_e,2)=sin(5.d0*gs_r)*cos(3.d0*gs_a)
      endif
      enddo
      do gs_i=1,25
      gs_a=xm2(mod(gs_i-1,5)+1,(gs_i-1)/5+1,1,gs_e)
     $ /0.005d0
      gs_r=ym2(mod(gs_i-1,5)+1,(gs_i-1)/5+1,1,gs_e)
     $ /0.005d0
      if (gs_mode.eq.1) then
      gs_p(gs_i,gs_e)=0.3d0+0.17d0*gs_a-0.08d0*gs_r**2
      else
      gs_p(gs_i,gs_e)=sin(3.d0*gs_a)*cos(4.d0*gs_r)
      endif
      enddo
      enddo
      call gs_mask(gs_x)
      call gs_h(gs_x,gs_y,1,gs_hr)
      call gs_g(gs_p,gs_y,1,gs_gr)
      call gs_d(gs_x,gs_dv,1,gs_dr)
      if (nid.eq.0) then
      open(991,file='gs_identity.dat',status='unknown',
     $ position='append')
      write(991,*) gs_mode,gs_hr,gs_gr,gs_dr
      close(991)
      endif
      if (gs_mode.eq.1.and.max(gs_hr,gs_gr,gs_dr).gt.1.d-8)
     $ then
      if (nid.eq.0) write(6,*) 'GS low-order identity FAIL'
      call exitt
      endif
      enddo
c Independent assembled manufactured algebraic state.
      do gs_e=1,nelv
      do gs_i=1,49
      gs_a=xm1(mod(gs_i-1,7)+1,(gs_i-1)/7+1,1,gs_e)
     $ /0.005d0
      gs_r=ym1(mod(gs_i-1,7)+1,(gs_i-1)/7+1,1,gs_e)
     $ /0.005d0
      gs_s=exp(-(gs_a**2+gs_r**2)/36.d0)
      gs_ref(gs_i,gs_e,1)=0.03d0*gs_s*
     $ (1.d0+0.15d0*sin(gs_a))+0.005d0*cos(gs_a/20.d0)
      gs_ref(gs_i,gs_e,2)=0.01d0*gs_r*gs_s+
     $ 0.003d0*sin(gs_r/10.d0)*cos(gs_a/20.d0)
      enddo
      do gs_i=1,25
      gs_a=xm2(mod(gs_i-1,5)+1,(gs_i-1)/5+1,1,gs_e)
     $ /0.005d0
      gs_r=ym2(mod(gs_i-1,5)+1,(gs_i-1)/5+1,1,gs_e)
     $ /0.005d0
      gs_pr(gs_i,gs_e)=0.2d0*exp(-(gs_a**2+gs_r**2)/36.d0)
     $ *cos(gs_a)+0.01d0*sin(gs_a/20.d0)
      gs_p(gs_i,gs_e)=1.d0
      enddo
      enddo
      call gs_mask(gs_ref)
      call gs_h(gs_ref,gs_b,2,gs_l)
      call gs_g(gs_pr,gs_y,2,gs_l)
      call gs_d(gs_ref,gs_target,2,gs_l)
      gs_a=gs_vdot(gs_ref,gs_y)
      gs_r=gs_pdot(gs_pr,gs_target)
      gs_adj=abs(gs_a-gs_r)/max(abs(gs_a),abs(gs_r),1.d-30)
      call gs_g(gs_p,gs_z,2,gs_l)
      gs_null=sqrt(max(0.d0,gs_vdot(gs_z,gs_z))/
     $ max(gs_vdot(gs_y,gs_y),1.d-60))
      call gs_g(gs_p,gs_t,0,gs_l)
      gs_native_null=sqrt(max(0.d0,gs_vdot(gs_t,gs_t))/
     $ max(gs_vdot(gs_y,gs_y),1.d-60))
      gs_l=max(gs_vdot(gs_t,gs_t),gs_vdot(gs_y,gs_y),1.d-60)
      gs_t(:,1:nelv,:)=gs_t(:,1:nelv,:)-gs_z(:,1:nelv,:)
      gs_null_defect=sqrt(max(0.d0,gs_vdot(gs_t,gs_t))/gs_l)
      gs_gauge=0
      if (gs_native_null.lt.1.d-10) gs_gauge=1
      gs_bflux=gs_flux_eval(gs_ref)
      gs_flux_defect=abs(gs_bflux-glsum(gs_target,gs_np))/
     $ (0.005d0**2)
      call gs_project(gs_pr,gs_gauge)
      gs_comp=abs(glsum(gs_target,gs_np))/
     $ max(sqrt(gs_pdot(gs_target,gs_target)*
     $ dble(25*nelgt)),1.d-30)
      if (nid.eq.0) then
      open(991,file='gs_preflight.dat',status='replace')
      write(991,*) gs_adj,gs_null,gs_gauge,gs_comp,
     $ gs_native_null,gs_null_defect,gs_flux_defect
      close(991)
      endif
      if (gs_adj.gt.1.d-8) call exitt
      if (gs_null_defect.gt.1.d-6) call exitt
      if (gs_gauge.eq.1.and.gs_null.gt.1.d-8) call exitt
      if (gs_flux_defect.gt.1.d-6) call exitt
      if (gs_gauge.eq.1.and.gs_comp.gt.1.d-9) call exitt
c Test baseline diagonal and patch PCG on identical H rhs.
      call gs_cg(gs_b,gs_x,0,min(gs_hmax,100),gs_tol,
     $ gs_diagit,gs_diagres,gs_diagok)
      call gs_cg(gs_b,gs_x,1,gs_hmax,gs_tol,
     $ gs_it,gs_hres,gs_ok)
      gs_t(:,1:nelv,:)=gs_x(:,1:nelv,:)-gs_ref(:,1:nelv,:)
      call gs_h(gs_t,gs_z,2,gs_l)
      gs_herr=sqrt(max(0.d0,gs_vdot(gs_t,gs_z))/
     $ max(gs_vdot(gs_ref,gs_b),1.d-60))
      gs_err=sqrt(max(0.d0,gs_vdot(gs_t,gs_t))/
     $ max(gs_vdot(gs_ref,gs_ref),1.d-60))
      call gs_mass(gs_t,gs_z)
      call gs_mass(gs_ref,gs_y)
      gs_l2err=sqrt(max(0.d0,gs_vdot(gs_t,gs_z))/
     $ max(gs_vdot(gs_ref,gs_y),1.d-60))
      if (nid.eq.0) then
      open(991,file='gs_helmholtz.dat',status='replace')
      write(991,*) gs_diagit,gs_diagres,gs_diagok
      write(991,*) gs_it,gs_hres,gs_ok,gs_herr,gs_err,gs_l2err
      close(991)
      endif
      if (gs_ok.ne.1) goto 900
c Momentum H v - G p = b, D v = target.
      call gs_g(gs_pr,gs_y,2,gs_l)
      gs_b(:,1:nelv,:)=gs_b(:,1:nelv,:)-gs_y(:,1:nelv,:)
      call gs_cg(gs_b,gs_pre,1,gs_hmax,gs_tol,
     $ gs_it,gs_vres,gs_ok)
      if (nid.eq.0) then
      open(991,file='gs_predictor.dat',status='replace')
      write(991,*) gs_it,gs_vres,gs_ok
      close(991)
      endif
      if (gs_ok.ne.1) goto 900
      call gs_d(gs_pre,gs_dv,2,gs_l)
      gs_rhs(:,1:nelv)=gs_target(:,1:nelv)-gs_dv(:,1:nelv)
      call gs_fgmres(gs_rhs,gs_p,gs_gauge,gs_pit,gs_pres,
     $ gs_pok)
c Even if outer did not converge, report true coupled residuals.
      call gs_g(gs_p,gs_y,2,gs_l)
      call gs_cg(gs_y,gs_cor,1,gs_hmax,gs_tol,
     $ gs_it,gs_vres,gs_ok)
      gs_x(:,1:nelv,:)=gs_pre(:,1:nelv,:)+gs_cor(:,1:nelv,:)
      call gs_mask(gs_x)
      call gs_d(gs_x,gs_dv,2,gs_l)
      gs_d0(:,1:nelv)=gs_dv(:,1:nelv)-gs_target(:,1:nelv)
      gs_dres=sqrt(gs_pdot(gs_d0,gs_d0)/
     $ max(gs_pdot(gs_rhs,gs_rhs),1.d-60))
      gs_flux=glsum(gs_dv,gs_np)
      gs_bflux=gs_flux_eval(gs_x)
      call gs_h(gs_x,gs_z,2,gs_l)
      gs_t(:,1:nelv,:)=gs_z(:,1:nelv,:)-gs_y(:,1:nelv,:)
     $ -gs_b(:,1:nelv,:)
      gs_mres=sqrt(gs_vdot(gs_t,gs_t)/
     $ max(gs_vdot(gs_b,gs_b),1.d-60))
      gs_t(:,1:nelv,:)=gs_x(:,1:nelv,:)-gs_ref(:,1:nelv,:)
      gs_err=sqrt(gs_vdot(gs_t,gs_t)/
     $ max(gs_vdot(gs_ref,gs_ref),1.d-60))
      call gs_h(gs_t,gs_z,2,gs_l)
      call gs_h(gs_ref,gs_y,2,gs_l)
      gs_herr=sqrt(max(0.d0,gs_vdot(gs_t,gs_z))/
     $ max(gs_vdot(gs_ref,gs_y),1.d-60))
      call gs_mass(gs_t,gs_z)
      call gs_mass(gs_ref,gs_y)
      gs_l2err=sqrt(max(0.d0,gs_vdot(gs_t,gs_z))/
     $ max(gs_vdot(gs_ref,gs_y),1.d-60))
      gs_d1(:,1:nelv)=gs_p(:,1:nelv)-gs_pr(:,1:nelv)
      call gs_project(gs_d1,gs_gauge)
      gs_perr=sqrt(gs_pdot(gs_d1,gs_d1)/
     $ max(gs_pdot(gs_pr,gs_pr),1.d-60))
      if (nid.eq.0) then
      open(991,file='gs_mixed.dat',status='replace')
      write(991,*) gs_pit,gs_pres,gs_pok,gs_vres,gs_ok,
     $ gs_dres,gs_mres,gs_err,gs_herr,gs_perr,gs_flux,gs_l2err,gs_bflux
      close(991)
      endif
      call gs_dump(gs_x,1)
      call gs_dump_p(gs_p,gs_pr)
      if (gs_pok.ne.1.or.gs_ok.ne.1) goto 900
c Separate projection with zero divergence target. Not N13 physics.
      gs_rhs(:,1:nelv)=-gs_target(:,1:nelv)
      call gs_fgmres(gs_rhs,gs_p,gs_gauge,gs_pit,gs_pres,
     $ gs_pok)
      call gs_g(gs_p,gs_y,2,gs_l)
      call gs_cg(gs_y,gs_cor,1,gs_hmax,gs_tol,
     $ gs_it,gs_vres,gs_ok)
      gs_x(:,1:nelv,:)=gs_ref(:,1:nelv,:)+gs_cor(:,1:nelv,:)
      call gs_mask(gs_x)
      call gs_d(gs_x,gs_dv,2,gs_l)
      gs_dres=sqrt(gs_pdot(gs_dv,gs_dv)/
     $ max(gs_pdot(gs_target,gs_target),1.d-60))
      gs_flux=glsum(gs_dv,gs_np)
      gs_bflux=gs_flux_eval(gs_x)
      if (nid.eq.0) then
      open(991,file='gs_projection.dat',status='replace')
      write(991,*) gs_pit,gs_pres,gs_pok,gs_vres,gs_ok,
     $ gs_dres,gs_flux,gs_bflux
      close(991)
      endif
      call gs_dump(gs_x,2)
  900 continue
      gs_elapsed=dnekclock()-gs_time0
      if (nid.eq.0) then
      open(991,file='GS_COMPLETE',status='replace')
      write(991,*) time,np,nelgt,gs_elapsed
      close(991)
      endif
      return
      end
      subroutine gs_init
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_i,gs_j,gs_e,gs_k,gs_b,gs_id,gs_n
      integer gs_ids(8),gs_ios,gs_num,gs_ct,gs_total
      integer gs_row(49),gs_ix,gs_iy,gs_own
      real gs_m(49,49),gs_kz(49,49),gs_kr(49,49)
      real gs_xyz(2,325),gs_xy(2),gs_err,gs_expected
      real gs_count(650),gs_work(650),gs_geo,gs_weight
      character*80 gs_fn
      data gs_ids /71,72,73,74,231,232,233,234/
      gs_n=49*nelv
      open(981,file='GS_CONFIG.dat',status='old')
      read(981,*) gs_hmax,gs_pmax,gs_tol,gs_ptol
      close(981)
      if (gs_hmax.lt.1.or.gs_pmax.lt.1.or.gs_tol.le.0.d0
     $ .or.gs_ptol.le.0.d0) call exitt
      gs_err=minval(bm2(:,:,:,1:nelv))
      if (glmin(gs_err,1).le.0.d0) call exitt
      call copy(gs_maskv(1,1,1),v1mask,gs_n)
      call copy(gs_maskv(1,1,2),v2mask,gs_n)
      call cfill(gs_h1,0.0001d0,gs_n)
      call cfill(gs_h2,75000.d0,gs_n)
      call rzero(gs_zero,gs_n)
      gs_map=0
      gs_slot=0
      gs_fluxw=0.d0
      open(981,file='GS_BOUNDARY.dat',status='old')
      read(981,*) gs_num
      gs_ct=0
      do gs_j=1,gs_num
      read(981,*) gs_id,gs_i,gs_b,gs_weight
      if (gs_i.lt.1.or.gs_i.gt.49.or.gs_b.lt.1.or.gs_b.gt.2)
     $ call exitt
      do gs_e=1,nelv
      if (lglel(gs_e).eq.gs_id) then
      gs_fluxw(gs_i,gs_e,gs_b)=gs_fluxw(gs_i,gs_e,gs_b)+
     $ gs_weight
      gs_ct=gs_ct+1
      endif
      enddo
      enddo
      close(981)
      if (iglsum(gs_ct,1).ne.gs_num) call exitt
      open(981,file='GS_PATCH.dat',status='old')
      read(981,*) gs_num
      if (gs_num.ne.325) call exitt
      do gs_i=1,325
      read(981,*) gs_xyz(:,gs_i)
      enddo
      do gs_i=1,650
      read(981,*) gs_factor(:,gs_i)
      enddo
      close(981)
      open(981,file='GS_MAP.dat',status='old')
      read(981,*) gs_num
      do gs_j=1,gs_num
      read(981,*) gs_id,gs_row
      do gs_e=1,nelv
      if (lglel(gs_e).eq.gs_id) gs_map(:,gs_e)=gs_row
      enddo
      enddo
      close(981)
      gs_ct=0
      gs_geo=0.d0
      gs_count=0.d0
      do gs_e=1,nelv
      do gs_i=1,49
      gs_k=gs_map(gs_i,gs_e)
      if (gs_k.eq.0) cycle
      gs_ix=mod(gs_i-1,7)+1
      gs_iy=(gs_i-1)/7+1
      gs_xy(1)=xm1(gs_ix,gs_iy,1,gs_e)/0.005d0
      gs_xy(2)=ym1(gs_ix,gs_iy,1,gs_e)/0.005d0
      gs_geo=max(gs_geo,maxval(abs(gs_xy-gs_xyz(:,gs_k))))
      gs_count(gs_k)=gs_count(gs_k)+vmult(gs_ix,gs_iy,1,gs_e)
      gs_count(gs_k+325)=gs_count(gs_k+325)+
     $ vmult(gs_ix,gs_iy,1,gs_e)
      gs_expected=1.d0
      if (abs(gs_xy(2)).lt.1.d-10) gs_expected=0.d0
      gs_geo=max(gs_geo,abs(gs_maskv(gs_i,gs_e,1)-1.d0))
      gs_geo=max(gs_geo,abs(gs_maskv(gs_i,gs_e,2)-gs_expected))
      enddo
      gs_diag(:,gs_e,1)=75000.d0*
     $ reshape(bm1(:,:,:,gs_e),(/49/))
      gs_diag(:,gs_e,2)=gs_diag(:,gs_e,1)
      do gs_b=1,8
      if (lglel(gs_e).ne.gs_ids(gs_b)) cycle
      gs_slot(gs_e)=gs_b
      gs_ct=gs_ct+1
      enddo
      enddo
c Load blocks on every rank: same immutable matrices, owned use only.
      do gs_k=1,8
      write(gs_fn,'("GO_",i6.6,".dat")') gs_ids(gs_k)
      open(981,file=gs_fn,status='old')
      read(981,*) gs_id
      if (gs_id.ne.gs_ids(gs_k)) call exitt
      do gs_i=1,74
      read(981,*) gs_xy
      enddo
      do gs_b=1,2
      do gs_i=1,49
      read(981,*) gs_m(:,gs_i)
      enddo
      do gs_i=1,49
      read(981,*) gs_kz(:,gs_i)
      enddo
      do gs_i=1,49
      read(981,*) gs_kr(:,gs_i)
      enddo
      do gs_i=1,98
      read(981,*) gs_db(:,gs_i,gs_b,gs_k)
      enddo
      if (gs_b.eq.2) gs_mb(:,:,gs_k)=gs_m
      gs_hb(:,:,gs_b,gs_k)=0.d0
      gs_hb(1:49,1:49,gs_b,gs_k)=75000.d0*gs_m+
     $ 0.0001d0*gs_kz
      gs_hb(50:98,50:98,gs_b,gs_k)=75000.d0*gs_m+
     $ 0.0001d0*gs_kr
      enddo
      close(981)
      enddo
      do gs_e=1,nelv
      gs_k=gs_slot(gs_e)
      if (gs_k.eq.0) cycle
      do gs_i=1,49
      gs_diag(gs_i,gs_e,1)=gs_hb(gs_i,gs_i,2,gs_k)
      gs_diag(gs_i,gs_e,2)=gs_hb(gs_i+49,gs_i+49,2,gs_k)
      enddo
      enddo
      do gs_i=1,2
      call dssum(gs_diag(1,1,gs_i),lx1,ly1,lz1)
      enddo
      gs_total=iglsum(gs_ct,1)
      call gop(gs_count,gs_work,'+  ',650)
      gs_geo=glmax(gs_geo,1)
      gs_err=maxval(abs(gs_count-1.d0))
      if (nid.eq.0) then
      open(981,file='gs_map_audit.dat',status='replace')
      write(981,*) gs_total,gs_geo,gs_err
      close(981)
      endif
      if (gs_total.ne.8.or.gs_geo.gt.1.d-8.or.gs_err.gt.1.d-8)
     $ call exitt
      gs_err=0.d0
      do gs_e=1,nelv
      do gs_j=1,2
      do gs_i=1,49
      if (gs_maskv(gs_i,gs_e,gs_j).eq.0.d0)
     $ gs_diag(gs_i,gs_e,gs_j)=1.d0
      if (gs_diag(gs_i,gs_e,gs_j).le.0.d0)
     $ gs_err=1.d0
      enddo
      enddo
      enddo
      gs_err=glmax(gs_err,1)
      if (gs_err.gt.0.d0) call exitt
      write(gs_fn,'("gs_owner_r",i5.5,".dat")') nid
      open(981,file=gs_fn,status='replace')
      do gs_e=1,nelv
      if (gs_slot(gs_e).gt.0) write(981,*) lglel(gs_e)
      enddo
      close(981)
      return
      end
      subroutine gs_mask(gs_x)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      real gs_x(49,lelv,2)
      gs_x(:,1:nelv,:)=gs_x(:,1:nelv,:)*gs_maskv(:,1:nelv,:)
      return
      end
      real function gs_vdot(gs_x,gs_y)
      include 'SIZE'
      include 'TOTAL'
      real gs_x(49,lelv,2),gs_y(49,lelv,2)
      integer gs_n
      gs_n=49*nelv
      gs_vdot=glsc3(gs_x(1,1,1),gs_y(1,1,1),vmult,gs_n)
     $ +glsc3(gs_x(1,1,2),gs_y(1,1,2),vmult,gs_n)
      return
      end
      real function gs_pdot(gs_x,gs_y)
      include 'SIZE'
      include 'TOTAL'
      real gs_x(25,lelv),gs_y(25,lelv)
      gs_pdot=glsc2(gs_x,gs_y,25*nelv)
      return
      end
      subroutine gs_h(gs_x,gs_y,gs_mode,gs_err)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_mode,gs_e,gs_k,gs_j
      real gs_x(49,lelv,2),gs_y(49,lelv,2)
      real gs_v(98),gs_w(98),gs_t(49),gs_err,gs_den
      real gs_tmp(49,lelv)
      save gs_tmp
      call ophx(gs_y(1,1,1),gs_y(1,1,2),gs_tmp,
     $ gs_x(1,1,1),gs_x(1,1,2),gs_zero,gs_h1,gs_h2)
      gs_err=0.d0
      if (gs_mode.gt.0) then
      do gs_e=1,nelv
      gs_k=gs_slot(gs_e)
      if (gs_k.eq.0) cycle
      gs_v(1:49)=gs_x(:,gs_e,1)
      gs_v(50:98)=gs_x(:,gs_e,2)
      gs_w=matmul(gs_hb(:,:,gs_mode,gs_k),gs_v)
      do gs_j=1,2
      gs_t=gs_w(1+49*(gs_j-1):49*gs_j)
      if (gs_mode.eq.1) then
      gs_den=maxval(abs(gs_y(:,gs_e,gs_j)*
     $ gs_maskv(:,gs_e,gs_j)))
      gs_err=max(gs_err,maxval(abs((gs_t-gs_y(:,gs_e,gs_j))
     $ *gs_maskv(:,gs_e,gs_j)))/max(gs_den,1.d-30))
      endif
      gs_y(:,gs_e,gs_j)=gs_t
      enddo
      enddo
      endif
      call gs_mask(gs_y)
      call dssum(gs_y(1,1,1),lx1,ly1,lz1)
      call dssum(gs_y(1,1,2),lx1,ly1,lz1)
      if (gs_mode.eq.1) gs_err=glmax(gs_err,1)
      return
      end
      subroutine gs_mass(gs_x,gs_y)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_e,gs_k,gs_j
      real gs_x(49,lelv,2),gs_y(49,lelv,2)
      do gs_e=1,nelv
      gs_k=gs_slot(gs_e)
      do gs_j=1,2
      if (gs_k.gt.0) then
      gs_y(:,gs_e,gs_j)=matmul(gs_mb(:,:,gs_k),
     $ gs_x(:,gs_e,gs_j))
      else
      gs_y(:,gs_e,gs_j)=gs_x(:,gs_e,gs_j)*
     $ reshape(bm1(:,:,:,gs_e),(/49/))
      endif
      enddo
      enddo
      call gs_mask(gs_y)
      call dssum(gs_y(1,1,1),lx1,ly1,lz1)
      call dssum(gs_y(1,1,2),lx1,ly1,lz1)
      return
      end
      subroutine gs_g(gs_p,gs_y,gs_mode,gs_err)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_mode,gs_e,gs_k,gs_j
      real gs_p(25,lelv),gs_y(49,lelv,2)
      real gs_w(98),gs_t(49),gs_err,gs_den
      real gs_tmp(49,lelv)
      save gs_tmp
      call opgradt(gs_y(1,1,1),gs_y(1,1,2),gs_tmp,gs_p)
      gs_err=0.d0
      if (gs_mode.gt.0) then
      do gs_e=1,nelv
      gs_k=gs_slot(gs_e)
      if (gs_k.eq.0) cycle
      gs_w=matmul(transpose(gs_db(:,:,gs_mode,gs_k)),
     $ gs_p(:,gs_e))
      do gs_j=1,2
      gs_t=gs_w(1+49*(gs_j-1):49*gs_j)
      if (gs_mode.eq.1) then
      gs_den=maxval(abs(gs_y(:,gs_e,gs_j)*
     $ gs_maskv(:,gs_e,gs_j)))
      gs_err=max(gs_err,maxval(abs((gs_t-gs_y(:,gs_e,gs_j))
     $ *gs_maskv(:,gs_e,gs_j)))/max(gs_den,1.d-30))
      endif
      gs_y(:,gs_e,gs_j)=gs_t
      enddo
      enddo
      endif
      call gs_mask(gs_y)
      call dssum(gs_y(1,1,1),lx1,ly1,lz1)
      call dssum(gs_y(1,1,2),lx1,ly1,lz1)
      if (gs_mode.eq.1) gs_err=glmax(gs_err,1)
      return
      end
      subroutine gs_d(gs_x,gs_p,gs_mode,gs_err)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_mode,gs_e,gs_k
      real gs_x(49,lelv,2),gs_p(25,lelv)
      real gs_v(98),gs_w(25),gs_err,gs_den
      call opdiv(gs_p,gs_x(1,1,1),gs_x(1,1,2),gs_zero)
      gs_err=0.d0
      if (gs_mode.gt.0) then
      do gs_e=1,nelv
      gs_k=gs_slot(gs_e)
      if (gs_k.eq.0) cycle
      gs_v(1:49)=gs_x(:,gs_e,1)
      gs_v(50:98)=gs_x(:,gs_e,2)
      gs_w=matmul(gs_db(:,:,gs_mode,gs_k),gs_v)
      if (gs_mode.eq.1) then
      gs_den=maxval(abs(gs_p(:,gs_e)))
      gs_err=max(gs_err,maxval(abs(gs_w-gs_p(:,gs_e)))/
     $ max(gs_den,1.d-30))
      endif
      gs_p(:,gs_e)=gs_w
      enddo
      endif
      if (gs_mode.eq.1) gs_err=glmax(gs_err,1)
      return
      end
      subroutine gs_pc(gs_r,gs_z,gs_use)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_use,gs_e,gs_i,gs_j,gs_k,gs_ix,gs_iy
      real gs_r(49,lelv,2),gs_z(49,lelv,2)
      real gs_q(650),gs_w(650),gs_t(650)
      gs_z(:,1:nelv,:)=gs_r(:,1:nelv,:)/gs_diag(:,1:nelv,:)
      if (gs_use.eq.0) then
      call gs_mask(gs_z)
      return
      endif
      gs_q=0.d0
      do gs_e=1,nelv
      do gs_i=1,49
      gs_k=gs_map(gs_i,gs_e)
      if (gs_k.eq.0) cycle
      gs_ix=mod(gs_i-1,7)+1
      gs_iy=(gs_i-1)/7+1
      do gs_j=1,2
      gs_q(gs_k+325*(gs_j-1))=gs_q(gs_k+325*(gs_j-1))+
     $ gs_r(gs_i,gs_e,gs_j)*vmult(gs_ix,gs_iy,1,gs_e)
      enddo
      enddo
      enddo
      call gop(gs_q,gs_w,'+  ',650)
      gs_t=matmul(transpose(gs_factor),gs_q)
      gs_w=matmul(gs_factor,gs_t)
      do gs_e=1,nelv
      do gs_i=1,49
      gs_k=gs_map(gs_i,gs_e)
      if (gs_k.eq.0) cycle
      do gs_j=1,2
      gs_z(gs_i,gs_e,gs_j)=gs_w(gs_k+325*(gs_j-1))
      enddo
      enddo
      enddo
      call gs_mask(gs_z)
      return
      end
      subroutine gs_cg(gs_b,gs_x,gs_use,gs_max,gs_eps,
     $ gs_it,gs_res,gs_ok)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_use,gs_max,gs_it,gs_ok,gs_k
      real gs_b(49,lelv,2),gs_x(49,lelv,2)
      real gs_r(49,lelv,2),gs_z(49,lelv,2)
      real gs_p(49,lelv,2),gs_a(49,lelv,2)
      real gs_eps,gs_res,gs_base,gs_rz,gs_old,gs_den
      real gs_alpha,gs_beta,gs_vdot,gs_err
      save gs_r,gs_z,gs_p,gs_a
      gs_x(:,1:nelv,:)=0.d0
      gs_r(:,1:nelv,:)=gs_b(:,1:nelv,:)
      gs_base=sqrt(max(0.d0,gs_vdot(gs_b,gs_b)))
      gs_it=0
      gs_ok=0
      gs_res=0.d0
      if (gs_base.eq.0.d0) then
      gs_ok=1
      return
      endif
      call gs_pc(gs_r,gs_z,gs_use)
      gs_p(:,1:nelv,:)=gs_z(:,1:nelv,:)
      gs_rz=gs_vdot(gs_r,gs_z)
      do gs_k=1,gs_max
      gs_it=gs_k
      if (.not.(gs_rz.gt.0.d0)) exit
      call gs_h(gs_p,gs_a,2,gs_err)
      gs_den=gs_vdot(gs_p,gs_a)
      if (.not.(gs_den.gt.0.d0)) exit
      gs_alpha=gs_rz/gs_den
      gs_x(:,1:nelv,:)=gs_x(:,1:nelv,:)+
     $ gs_alpha*gs_p(:,1:nelv,:)
      gs_r(:,1:nelv,:)=gs_r(:,1:nelv,:)-
     $ gs_alpha*gs_a(:,1:nelv,:)
      gs_res=sqrt(gs_vdot(gs_r,gs_r))/gs_base
c Recompute true residual periodically and at requested convergence.
      if (mod(gs_k,50).eq.0.or.gs_res.le.gs_eps) then
      call gs_h(gs_x,gs_a,2,gs_err)
      gs_r(:,1:nelv,:)=gs_b(:,1:nelv,:)-gs_a(:,1:nelv,:)
      gs_res=sqrt(gs_vdot(gs_r,gs_r))/gs_base
      if (gs_res.le.gs_eps) exit
      call gs_pc(gs_r,gs_z,gs_use)
      gs_p(:,1:nelv,:)=gs_z(:,1:nelv,:)
      gs_rz=gs_vdot(gs_r,gs_z)
      cycle
      endif
      gs_old=gs_rz
      call gs_pc(gs_r,gs_z,gs_use)
      gs_rz=gs_vdot(gs_r,gs_z)
      gs_beta=gs_rz/gs_old
      gs_p(:,1:nelv,:)=gs_z(:,1:nelv,:)+
     $ gs_beta*gs_p(:,1:nelv,:)
      enddo
      call gs_h(gs_x,gs_a,2,gs_err)
      gs_r(:,1:nelv,:)=gs_b(:,1:nelv,:)-gs_a(:,1:nelv,:)
      gs_res=sqrt(gs_vdot(gs_r,gs_r))/gs_base
      if (gs_res.le.gs_eps) gs_ok=1
      return
      end
      subroutine gs_project(gs_p,gs_gauge)
      include 'SIZE'
      include 'TOTAL'
      integer gs_gauge
      real gs_p(25,lelv),gs_mean
      if (gs_gauge.eq.0) return
      gs_mean=glsum(gs_p,25*nelv)/dble(25*nelgt)
      gs_p(:,1:nelv)=gs_p(:,1:nelv)-gs_mean
      return
      end
      subroutine gs_schur(gs_p,gs_q,gs_gauge,gs_ok,gs_res)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_gauge,gs_ok,gs_it
      real gs_p(25,lelv),gs_q(25,lelv)
      real gs_gv(49,lelv,2),gs_x(49,lelv,2)
      real gs_res,gs_err
      save gs_gv,gs_x
      call gs_g(gs_p,gs_gv,2,gs_err)
      call gs_cg(gs_gv,gs_x,1,gs_hmax,gs_tol,
     $ gs_it,gs_res,gs_ok)
      call gs_d(gs_x,gs_q,2,gs_err)
      call gs_project(gs_q,gs_gauge)
      if (nid.eq.0) then
      open(992,file='gs_inner.dat',status='unknown',
     $ position='append')
      write(992,*) gs_it,gs_res,gs_ok
      close(992)
      endif
      return
      end
      subroutine gs_fgmres(gs_b,gs_x,gs_gauge,gs_it,
     $ gs_res,gs_ok)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_gauge,gs_it,gs_ok,gs_j,gs_i,gs_k
      integer gs_m,gs_l,gs_inner
      parameter (gs_m=20)
      real gs_b(25,lelv),gs_x(25,lelv)
      real gs_v(25,lelv,gs_m+1),gs_z(25,lelv,gs_m)
      real gs_r(25,lelv),gs_w(25,lelv),gs_bp(25,lelv)
      real gs_hh(gs_m+1,gs_m),gs_cs(gs_m),gs_sn(gs_m)
      real gs_gs(gs_m+1),gs_y(gs_m)
      real gs_res,gs_base,gs_norm,gs_tmp,gs_t,gs_innerres
      real gs_pdot
      save gs_v,gs_z,gs_r,gs_w,gs_bp
      gs_bp(:,1:nelv)=gs_b(:,1:nelv)
      call gs_project(gs_bp,gs_gauge)
      gs_x(:,1:nelv)=0.d0
      gs_r(:,1:nelv)=gs_bp(:,1:nelv)
      gs_base=sqrt(gs_pdot(gs_bp,gs_bp))
      gs_it=0
      gs_ok=0
      gs_res=0.d0
      if (gs_base.eq.0.d0) then
      gs_ok=1
      return
      endif
      gs_res=1.d0
      do while (gs_it.lt.gs_pmax)
      gs_norm=sqrt(gs_pdot(gs_r,gs_r))
      if (gs_norm/gs_base.le.gs_ptol) exit
      gs_v(:,1:nelv,1)=gs_r(:,1:nelv)/gs_norm
      gs_hh=0.d0
      gs_gs=0.d0
      gs_gs(1)=gs_norm
      gs_l=0
      do gs_j=1,min(gs_m,gs_pmax-gs_it)
      gs_it=gs_it+1
c Right pressure mass preconditioner (not native SEMG).
      gs_z(:,1:nelv,gs_j)=gs_v(:,1:nelv,gs_j)/
     $ reshape(bm2(:,:,:,1:nelv),(/25,nelv/))
      call gs_project(gs_z(1,1,gs_j),gs_gauge)
      call gs_schur(gs_z(1,1,gs_j),gs_w,gs_gauge,
     $ gs_inner,gs_innerres)
      if (gs_inner.ne.1) return
c Twice modified Gram-Schmidt.
      do gs_k=1,2
      do gs_i=1,gs_j
      gs_tmp=gs_pdot(gs_w,gs_v(1,1,gs_i))
      gs_hh(gs_i,gs_j)=gs_hh(gs_i,gs_j)+gs_tmp
      gs_w(:,1:nelv)=gs_w(:,1:nelv)-
     $ gs_tmp*gs_v(:,1:nelv,gs_i)
      enddo
      enddo
      gs_hh(gs_j+1,gs_j)=sqrt(gs_pdot(gs_w,gs_w))
      if (gs_hh(gs_j+1,gs_j).gt.1.d-30) then
      gs_v(:,1:nelv,gs_j+1)=gs_w(:,1:nelv)/
     $ gs_hh(gs_j+1,gs_j)
      endif
      do gs_i=1,gs_j-1
      gs_tmp=gs_cs(gs_i)*gs_hh(gs_i,gs_j)+
     $ gs_sn(gs_i)*gs_hh(gs_i+1,gs_j)
      gs_hh(gs_i+1,gs_j)=-gs_sn(gs_i)*gs_hh(gs_i,gs_j)+
     $ gs_cs(gs_i)*gs_hh(gs_i+1,gs_j)
      gs_hh(gs_i,gs_j)=gs_tmp
      enddo
      gs_t=sqrt(gs_hh(gs_j,gs_j)**2+gs_hh(gs_j+1,gs_j)**2)
      if (.not.(gs_t.gt.1.d-30)) exit
      gs_cs(gs_j)=gs_hh(gs_j,gs_j)/gs_t
      gs_sn(gs_j)=gs_hh(gs_j+1,gs_j)/gs_t
      gs_hh(gs_j,gs_j)=gs_t
      gs_hh(gs_j+1,gs_j)=0.d0
      gs_gs(gs_j+1)=-gs_sn(gs_j)*gs_gs(gs_j)
      gs_gs(gs_j)=gs_cs(gs_j)*gs_gs(gs_j)
      gs_l=gs_j
      if (abs(gs_gs(gs_j+1))/gs_base.le.gs_ptol) exit
      if (sqrt(gs_pdot(gs_w,gs_w)).le.1.d-30) exit
      enddo
      if (gs_l.eq.0) return
      do gs_i=gs_l,1,-1
      gs_y(gs_i)=gs_gs(gs_i)
      do gs_k=gs_i+1,gs_l
      gs_y(gs_i)=gs_y(gs_i)-gs_hh(gs_i,gs_k)*gs_y(gs_k)
      enddo
      gs_y(gs_i)=gs_y(gs_i)/gs_hh(gs_i,gs_i)
      enddo
      do gs_i=1,gs_l
      gs_x(:,1:nelv)=gs_x(:,1:nelv)+
     $ gs_y(gs_i)*gs_z(:,1:nelv,gs_i)
      enddo
      call gs_project(gs_x,gs_gauge)
      call gs_schur(gs_x,gs_w,gs_gauge,gs_inner,gs_innerres)
      if (gs_inner.ne.1) return
      gs_r(:,1:nelv)=gs_bp(:,1:nelv)-gs_w(:,1:nelv)
      gs_res=sqrt(gs_pdot(gs_r,gs_r))/gs_base
      if (nid.eq.0) then
      open(992,file='gs_outer.dat',status='unknown',
     $ position='append')
      write(992,*) gs_it,gs_res
      close(992)
      endif
      if (gs_res.le.gs_ptol) exit
      enddo
      if (gs_res.le.gs_ptol) gs_ok=1
      return
      end
      subroutine gs_dump(gs_x,gs_stage)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_stage,gs_i,gs_e
      real gs_x(49,lelv,2)
      character*80 gs_fn
      write(gs_fn,'("gs_field_",i1,"_r",i5.5,".dat")')
     $ gs_stage,nid
      open(993,file=gs_fn,status='replace')
      do gs_e=1,nelv
      if (gs_slot(gs_e).eq.0) cycle
      do gs_i=1,49
      write(993,'(2i8,2es26.16)') lglel(gs_e),gs_i,
     $ gs_x(gs_i,gs_e,1),gs_x(gs_i,gs_e,2)
      enddo
      enddo
      close(993)
      return
      end
      real function gs_flux_eval(gs_x)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      real gs_x(49,lelv,2)
      integer gs_n
      gs_n=49*nelv
      gs_flux_eval=glsc2(gs_x(1,1,1),gs_fluxw(1,1,1),gs_n)
     $ +glsc2(gs_x(1,1,2),gs_fluxw(1,1,2),gs_n)
      return
      end
      subroutine gs_dump_p(gs_p,gs_ref)
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer gs_i,gs_e
      real gs_p(25,lelv),gs_ref(25,lelv)
      character*80 gs_fn
      write(gs_fn,'("gs_pressure_r",i5.5,".dat")') nid
      open(993,file=gs_fn,status='replace')
      do gs_e=1,nelv
      if (gs_slot(gs_e).eq.0) cycle
      do gs_i=1,25
      write(993,'(2i8,2es26.16)') lglel(gs_e),gs_i,
     $ gs_p(gs_i,gs_e),gs_ref(gs_i,gs_e)
      enddo
      enddo
      close(993)
      return
      end
"""

def lamb(zr,c,a,nu,rho):
    z,r=np.moveaxis(np.asarray(zr),-1,0)
    s=np.hypot(z,r)/a
    if np.any(s<=1e-12): raise ValueError("singular Lamb continuation")
    x=z/(a*s); st=r/(a*s)
    un=np.zeros_like(s); ut=un.copy(); p=un.copy()
    for n,(P,F) in enumerate(c,1):
        L=Legendre.basis(n); norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(x); dY=-norm*st*L.deriv()(x)
        A=n*(n+3)/(2*(2*n+3))*s**(n+1)
        B=.25*n*(n-2)*s**(-n)
        C=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        H=n*(n+1)*s**(n-1)
        I=.5*n*(n-2)*(2*n+1)*s**(-n)
        K=-.5*n*n*(2*n-1)*s**(-n-2)
        pr=A/(n+3)-C/n; fr=H/(n+1)-K/n
        pt=(A+C)/(n*(n+1)); ft=(H+K)/(n*(n+1))
        if n==2:
            pr-=.25*n*s**(-n); fr-=.5*n*(2*n+1)*s**(-n)
        else:
            pr+=B/(2-n); fr+=I/(2-n)
            pt+=B/(n*(n+1)); ft+=I/(n*(n+1))
        un+=nu/a*(pr*P+fr*F)*Y
        ut+=nu/a*(pt*P+ft*F)*dY
        p+=rho*nu**2/a**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P-n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    return np.stack([un*x-ut*st,un*st+ut*x,p],axis=-1)



def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def read_block(src,eid):
    with (src/f'GO_{eid:06d}.dat').open() as f:
        if int(f.readline())!=eid:raise ValueError('bad block ID')
        def rows(n,m):
            v=np.array([list(map(float,f.readline().split())) for _ in range(n)])
            if v.shape!=(n,m) or not np.isfinite(v).all():raise ValueError(f'bad block {eid}')
            return v
        x=rows(49,2);p=rows(25,2)
        b=[[rows(49,49).T,rows(49,49).T,rows(49,49).T,rows(98,25).T] for _ in range(2)]
        if f.read().strip():raise ValueError('trailing block data')
    return x,p,b

def patch_quadrature(nodes,order=24):
    lo=nodes.min(0);hi=nodes.max(0)
    zl,rl=lo;zh,rh=hi;q,w=leggauss(order);cuts=[zl,zh]
    for rad in (1.,1.05,1.8):
        for r in (rl,rh):
            if r<=rad:
                for z in (-np.sqrt(rad*rad-r*r),np.sqrt(rad*rad-r*r)):
                    if zl<z<zh:cuts.append(z)
    cuts=sorted(set(cuts));pts=[];ws=[]
    for l,h in zip(cuts[:-1],cuts[1:]):
        for z,wz in zip((l+h)/2+(h-l)/2*q,w*(h-l)/2):
            r0=max(rl,np.sqrt(max(0.,1-z*z)))
            if r0>=rh:continue
            rb=[r0,rh]
            for rad in (1.05,1.8):
                rr=np.sqrt(max(0.,rad*rad-z*z))
                if r0<rr<rh:rb.append(rr)
            rb.sort()
            for l2,h2 in zip(rb[:-1],rb[1:]):
                r=(l2+h2)/2+(h2-l2)/2*q
                pts.extend(np.column_stack([np.full(order,z),r]))
                ws.extend(wz*w*(h2-l2)/2*r)
    x=np.asarray(pts);w=np.asarray(ws)
    return x,w

def tensor_basis(x,nodes,n):
    lo=nodes.min(0);hi=nodes.max(0)
    ref=2*(x-lo)/(hi-lo)-1
    bx=legvander(ref[:,0],n-1)@np.linalg.inv(legvander(2*(nodes[:n,0]-lo[0])/(hi[0]-lo[0])-1,n-1))
    by=legvander(ref[:,1],n-1)@np.linalg.inv(legvander(2*(nodes[::n,1]-lo[1])/(hi[1]-lo[1])-1,n-1))
    return np.einsum('ni,nj->nij',by,bx).reshape(len(x),n*n)

def gamma_value(pts):
    s=np.linalg.norm(pts,axis=1);g=s*s-1;t=np.clip((s-1.05)/.75,0,1)
    b=t**3*(10-15*t+6*t*t)
    return (1-b)*g+b

def manufactured_nodes(nodes):
    z,r=nodes.T;s=np.exp(-(z*z+r*r)/36.)
    return np.column_stack([.03*s*(1+.15*np.sin(z))+.005*np.cos(z/20.),
                            .01*r*s+.003*np.sin(r/10.)*np.cos(z/20.)])

def local_accuracy(out,meta,values,refvalues):
    # Actual solved pressure DOFs and actual projected reference from Fortran.
    files=sorted(out.glob('gs_pressure_r*.dat'))
    if len(files)!=8:raise ValueError('missing pressure rank dumps')
    d=np.asarray([line.split() for p in files for line in p.read_text().splitlines() if line.strip()],float)
    if d.shape!=(200,4) or not np.isfinite(d).all() or len(set(map(tuple,d[:,:2])))!=200:
        raise ValueError('bad pressure dump')
    eu=nu=ep=npres=0.;peak=0.
    for k,e in meta.items():
        nodes=np.asarray(e['nodes']);x,w=patch_quadrature(nodes,24)
        B=tensor_basis(x,nodes,7);g=gamma_value(x)
        du=g[:,None]*(B@(values[int(k)]-refvalues[int(k)]))
        u=g[:,None]*(B@refvalues[int(k)])
        eu+=np.sum(w*np.sum(du**2,axis=1));nu+=np.sum(w*np.sum(u**2,axis=1))
        peak=max(peak,float(np.max(np.linalg.norm(du,axis=1))))
        pr=d[d[:,0]==int(k)];pr=pr[np.argsort(pr[:,1]),2:]
        if pr.shape!=(25,2):raise ValueError('missing pressure element')
        # pressure nodes are interior, so normalize using velocity element bounds.
        lo=nodes.min(0);hi=nodes.max(0);pn=np.asarray(e['pressure_nodes'])
        q=2*(x-lo)/(hi-lo)-1;pn=2*(pn-lo)/(hi-lo)-1
        bx=legvander(q[:,0],4)@np.linalg.inv(legvander(pn[:5,0],4))
        by=legvander(q[:,1],4)@np.linalg.inv(legvander(pn[::5,1],4))
        P=np.einsum('ni,nj->nij',by,bx).reshape(len(x),25)
        epr=P@(pr[:,0]-pr[:,1]);pref=P@pr[:,1]
        ep+=np.sum(w*epr**2);npres+=np.sum(w*pref**2)
    return dict(local_velocity_L2_relative=float(np.sqrt(eu/max(nu,1e-60))),
                local_pressure_L2_relative=float(np.sqrt(ep/max(npres,1e-60))),
                local_velocity_error_max=peak,quadrature_order=24)


# Stage 2C-7C-R: pressure-only recovery. The previous full H,D,M actions
# and physical reconstruction remain unchanged.
PC_IDS = {'mass': 0, 'semg': 1, 'hybrid': 2, 'patch': 3}

def replace_one(s, old, new):
    if s.count(old) != 1:
        raise ValueError(f'Fortran patch anchor count {s.count(old)}: {old[:100]!r}')
    return s.replace(old, new, 1)

PPC_FORTRAN = r"""
      subroutine gs_ppc_init
      include 'SIZE'
      include 'TOTAL'
      integer gs_pc_kind,gs_restart,gs_i,gs_n
      parameter (gs_pc_kind=@PC@,gs_restart=@RESTART@)
      real gs_pf(200,200),gs_saved_pc(2)
      common /gs_ppc_block/ gs_pf
      common /gs_ppc_saved/ gs_saved_pc
      save /gs_ppc_block/,/gs_ppc_saved/
      gs_saved_pc(1)=param(42)
      gs_saved_pc(2)=param(43)
      open(982,file='GS_PRESSURE_PATCH.dat',status='old')
      read(982,*) gs_n
      if (gs_n.ne.200) call exitt
      do gs_i=1,200
      read(982,*) gs_pf(:,gs_i)
      enddo
      close(982)
      if (.not.(maxval(abs(gs_pf)).lt.1.d150)) call exitt
      if (nid.eq.0) then
      open(982,file='gs_ppc_setup.dat',status='replace')
      write(982,*) gs_pc_kind,gs_restart,param(40),param(42),
     $ param(43),merge(1,0,ifvcor),0
      close(982)
      endif
c In a zero-step run nek_init skips prinit. Only initialize it once,
c after the usual geometry and physical BC setup, in this diagnostic.
      if (gs_pc_kind.eq.1.or.gs_pc_kind.eq.2) then
      if (nsteps.ne.0.or.abs(fintim).gt.1.d-30) call exitt
      if (param(40).ne.0.d0) call exitt
c The frozen custom core logged P042=1. Native additive SEMG
c is documented with P042=0 and P043=0. This is an isolated
c preconditioner-only diagnostic, not a production solver change.
      param(42)=0.d0
      param(43)=0.d0
      ifield=1
      call prinit
      ifield=1
      if (param(40).ne.0.d0.or.param(42).ne.0.d0.or.
     $ param(43).ne.0.d0) call exitt
      endif
      if (nid.eq.0) then
      open(982,file='gs_ppc_setup.dat',status='unknown',
     $ position='append')
      write(982,*) gs_pc_kind,gs_restart,param(40),param(42),
     $ param(43),merge(1,0,ifvcor),1
      close(982)
      endif
      return
      end

      subroutine gs_ppc_restore
      include 'SIZE'
      include 'TOTAL'
      integer gs_pc_kind,gs_restart
      parameter (gs_pc_kind=@PC@,gs_restart=@RESTART@)
      real gs_saved_pc(2)
      common /gs_ppc_saved/ gs_saved_pc
      save /gs_ppc_saved/
      param(42)=gs_saved_pc(1)
      param(43)=gs_saved_pc(2)
      if (nid.eq.0) then
      open(982,file='gs_ppc_setup.dat',status='unknown',
     $ position='append')
      write(982,*) gs_pc_kind,gs_restart,param(40),param(42),
     $ param(43),merge(1,0,ifvcor),2
      close(982)
      endif
      return
      end

      subroutine gs_ppc_gauge_check(gs_gauge)
      include 'SIZE'
      include 'TOTAL'
      integer gs_gauge,gs_pc_kind,gs_native_gauge
      parameter (gs_pc_kind=@PC@)
      gs_native_gauge=merge(1,0,ifvcor)
      if (nid.eq.0) then
      open(982,file='gs_ppc_gauge.dat',status='replace')
      write(982,*) gs_pc_kind,gs_gauge,gs_native_gauge
      close(982)
      endif
c hsmg_solve can internally call ortho. Do not use it if the native
c constant-pressure decision contradicts the actual hybrid operator.
      if (gs_pc_kind.eq.1.or.gs_pc_kind.eq.2) then
      if (gs_native_gauge.ne.gs_gauge) call exitt
      endif
      return
      end

      subroutine gs_ppc(gs_r,gs_z,gs_gauge,gs_phase,gs_it,
     $ gs_ok)
      include 'SIZE'
      include 'TOTAL'
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_int/
      integer gs_pc_kind,gs_gauge,gs_phase,gs_it,gs_ok
      integer gs_e,gs_k,gs_j
      parameter (gs_pc_kind=@PC@)
      real gs_pf(200,200),gs_r(25,lelv),gs_z(25,lelv)
      real gs_in(25,lelv),gs_q(200),gs_w(200),gs_t(200)
      real gs_pdot,gs_rn,gs_zn,gs_rz
      common /gs_ppc_block/ gs_pf
      save /gs_ppc_block/,gs_in
c Pure mass is the historical control, with the chosen new restart.
      if (gs_pc_kind.eq.0) then
      gs_z(:,1:nelv)=gs_r(:,1:nelv)/
     $ reshape(bm2(:,:,:,1:nelv),(/25,nelv/))
      else
      gs_z(:,1:nelv)=0.d0
      if (gs_pc_kind.eq.1.or.gs_pc_kind.eq.2) then
c Native coarse/Schwarz is a right preconditioner, NOT the hybrid S.
c Copy RHS since native scratch routines may modify input.
      gs_in(:,1:nelv)=gs_r(:,1:nelv)
      call hsmg_solve(gs_z,gs_in)
      gs_z(:,1:nelv)=75000.d0*gs_z(:,1:nelv)
      endif
c Viscous pressure mass term. Dimensions match the existing GS H.
      gs_z(:,1:nelv)=gs_z(:,1:nelv)+0.0001d0*
     $ gs_r(:,1:nelv)/reshape(bm2(:,:,:,1:nelv),(/25,nelv/))
      endif
c Add local Schur inverse only as a preconditioner. Pressure DOFs
c are element-local (PnPn-2); do not use velocity multiplicity here.
      if (gs_pc_kind.eq.2.or.gs_pc_kind.eq.3) then
      gs_q=0.d0
      do gs_e=1,nelv
      gs_k=gs_slot(gs_e)
      if (gs_k.eq.0) cycle
      gs_q(25*(gs_k-1)+1:25*gs_k)=gs_r(:,gs_e)
      enddo
      call gop(gs_q,gs_w,'+  ',200)
      gs_t=matmul(transpose(gs_pf),gs_q)
      gs_w=matmul(gs_pf,gs_t)
      do gs_e=1,nelv
      gs_k=gs_slot(gs_e)
      if (gs_k.eq.0) cycle
      gs_z(:,gs_e)=gs_z(:,gs_e)+
     $ gs_w(25*(gs_k-1)+1:25*gs_k)
      enddo
      endif
      call gs_project(gs_z,gs_gauge)
      gs_rn=gs_pdot(gs_r,gs_r)
      gs_zn=gs_pdot(gs_z,gs_z)
      gs_rz=gs_pdot(gs_r,gs_z)
      gs_ok=0
      if (gs_rn.gt.0.d0.and.gs_rn.lt.1.d300.and.
     $ gs_zn.gt.0.d0.and.gs_zn.lt.1.d300.and.
     $ abs(gs_rz).lt.1.d300) gs_ok=1
      if (nid.eq.0) then
      open(982,file='gs_ppc_trace.dat',status='unknown',
     $ position='append')
      write(982,*) gs_phase,gs_it,gs_rn,gs_zn,gs_rz,gs_ok
      close(982)
      endif
      return
      end
"""

def make_fortran_base(pc='hybrid',restart=60,verify_htol=1e-10):
    if pc not in PC_IDS or not 10<=restart<=120 or not 0<verify_htol<1:
        raise ValueError('invalid pressure recovery controls')
    # This must remain identical to the known GS source until these
    # explicit, count-checked changes are made.
    f=FORTRAN
    verify=f'{verify_htol:.17e}'.replace('e','d')
    f=replace_one(f,'      real gs_l2err\n','      real gs_l2err,gs_verifytol\n'
                  f'      parameter (gs_verifytol={verify})\n')
    f=replace_one(f,'      call gs_init\n','      call gs_ppc_init\n      call gs_init\n')
    f=replace_one(f,'  900 continue\n      gs_elapsed=',
                  '  900 continue\n      call gs_ppc_restore\n      gs_elapsed=')
    f=replace_one(f,'      if (gs_gauge.eq.1.and.gs_comp.gt.1.d-9) call exitt\n',
                  '      if (gs_gauge.eq.1.and.gs_comp.gt.1.d-9) call exitt\n'
                  '      call gs_ppc_gauge_check(gs_gauge)\n')
    target='      call gs_fgmres(gs_rhs,gs_p,gs_gauge,gs_pit,gs_pres,\n     $ gs_pok)\n'
    if f.count(target)!=2:raise ValueError('expected mixed and projection calls')
    f=f.replace(target,target.replace('gs_pok)','gs_pok,1)'),1)
    f=replace_one(f,target,target.replace('gs_pok)','gs_pok,2)'))
    # Both final pressure corrections get the independent tighter H solve.
    target='      call gs_cg(gs_y,gs_cor,1,gs_hmax,gs_tol,\n'
    if f.count(target)!=2:raise ValueError('expected two final correction calls')
    f=f.replace(target,'      call gs_cg(gs_y,gs_cor,1,gs_hmax,\n'
                '     $ min(gs_tol,gs_verifytol),\n')
    f=replace_one(f,'      if (gs_pok.ne.1.or.gs_ok.ne.1) goto 900\n'
                  'c Separate projection with zero divergence target. Not N13 physics.\n',
                  'c Projection is independent of the mixed pressure result.\n'
                  'c Always report it even if the mixed outer solve failed.\n')
    # Patch the Schur routine separately, preserving the H,D,G actions.
    ia=f.index('      subroutine gs_schur(')
    ib=f.index('      subroutine gs_fgmres(',ia)
    sch=f[ia:ib]
    sch=replace_one(sch,'      subroutine gs_schur(gs_p,gs_q,gs_gauge,gs_ok,gs_res)\n',
                    '      subroutine gs_schur(gs_p,gs_q,gs_gauge,gs_ok,\n'
                    '     $ gs_res,gs_phase,gs_check)\n')
    sch=replace_one(sch,'      integer gs_gauge,gs_ok,gs_it\n',
                    '      integer gs_gauge,gs_ok,gs_it,gs_phase,gs_check\n')
    sch=replace_one(sch,'      real gs_res,gs_err\n','      real gs_res,gs_err,gs_eps,gs_verifytol\n'
                    f'      parameter (gs_verifytol={verify})\n')
    sch=replace_one(sch,'      call gs_cg(gs_gv,gs_x,1,gs_hmax,gs_tol,\n',
                    '      gs_eps=gs_tol\n'
                    '      if (gs_check.eq.1) gs_eps=min(gs_tol,gs_verifytol)\n'
                    '      call gs_cg(gs_gv,gs_x,1,gs_hmax,gs_eps,\n')
    sch=replace_one(sch,'      write(992,*) gs_it,gs_res,gs_ok\n      close(992)\n',
                    '      write(992,*) gs_it,gs_res,gs_ok\n      close(992)\n'
                    "      open(992,file='gs_inner_trace.dat',status='unknown',\n"
                    "     $ position='append')\n"
                    '      write(992,*) gs_phase,gs_check,gs_it,gs_eps,\n'
                    '     $ gs_res,gs_ok\n'
                    '      close(992)\n')
    f=f[:ia]+sch+f[ib:]
    ia=f.index('      subroutine gs_fgmres(')
    ib=f.index('      subroutine gs_dump(',ia)
    gm=f[ia:ib]
    gm=replace_one(gm,'     $ gs_res,gs_ok)\n','     $ gs_res,gs_ok,gs_phase)\n')
    gm=replace_one(gm,'      integer gs_m,gs_l,gs_inner\n      parameter (gs_m=20)\n',
                   '      integer gs_m,gs_l,gs_inner,gs_phase,gs_pcok\n'
                   f'      parameter (gs_m={restart})\n')
    gm=replace_one(gm,'      real gs_pdot\n','      real gs_pdot,gs_est,gs_fluxdef\n'
                   '      logical gs_fluxok\n')
    gm=replace_one(gm,'      if (gs_norm/gs_base.le.gs_ptol) exit\n',
                   '      gs_fluxdef=abs(glsum(gs_r,25*nelv))/0.005d0**2\n'
                   '      gs_fluxok=gs_phase.ne.2.or.gs_fluxdef.le.5.d-7\n'
                   '      if (gs_norm/gs_base.le.gs_ptol.and.gs_fluxok) exit\n')
    gm=replace_one(gm,'c Right pressure mass preconditioner (not native SEMG).\n'
                   '      gs_z(:,1:nelv,gs_j)=gs_v(:,1:nelv,gs_j)/\n'
                   '     $ reshape(bm2(:,:,:,1:nelv),(/25,nelv/))\n'
                   '      call gs_project(gs_z(1,1,gs_j),gs_gauge)\n',
                   'c Right preconditioner; does not change the true hybrid S.\n'
                   '      call gs_ppc(gs_v(1,1,gs_j),gs_z(1,1,gs_j),\n'
                   '     $ gs_gauge,gs_phase,gs_it,gs_pcok)\n'
                   '      if (gs_pcok.ne.1) return\n')
    gm=replace_one(gm,'     $ gs_inner,gs_innerres)\n',
                   '     $ gs_inner,gs_innerres,gs_phase,0)\n')
    gm=replace_one(gm,'      call gs_schur(gs_x,gs_w,gs_gauge,gs_inner,gs_innerres)\n',
                   '      call gs_schur(gs_x,gs_w,gs_gauge,gs_inner,\n'
                   '     $ gs_innerres,gs_phase,1)\n')
    gm=replace_one(gm,'      if (abs(gs_gs(gs_j+1))/gs_base.le.gs_ptol) exit\n',
                   '      if (abs(gs_gs(gs_j+1))/gs_base.le.gs_ptol.and.\n'
                   '     $ gs_fluxok) exit\n')
    gm=replace_one(gm,'      gs_res=sqrt(gs_pdot(gs_r,gs_r))/gs_base\n'
                   '      if (nid.eq.0) then\n',
                   '      gs_res=sqrt(gs_pdot(gs_r,gs_r))/gs_base\n'
                   '      gs_est=abs(gs_gs(gs_l+1))/gs_base\n'
                   '      gs_fluxdef=abs(glsum(gs_r,25*nelv))/0.005d0**2\n'
                   '      gs_fluxok=gs_phase.ne.2.or.gs_fluxdef.le.5.d-7\n'
                   '      if (nid.eq.0) then\n')
    gm=replace_one(gm,'      write(992,*) gs_it,gs_res\n      close(992)\n',
                   '      write(992,*) gs_it,gs_res\n      close(992)\n'
                   "      open(992,file='gs_outer_trace.dat',status='unknown',\n"
                   "     $ position='append')\n"
                   '      write(992,*) gs_phase,gs_it,gs_est,gs_res,\n'
                   '     $ gs_fluxdef\n'
                   '      close(992)\n')
    gm=replace_one(gm,'      if (gs_res.le.gs_ptol) exit\n',
                   '      if (gs_res.le.gs_ptol.and.gs_fluxok) exit\n')
    gm=replace_one(gm,'      if (gs_res.le.gs_ptol) gs_ok=1\n',
                   '      if (gs_res.le.gs_ptol.and.gs_fluxok) gs_ok=1\n')
    f=f[:ia]+gm+f[ib:]
    f+=PPC_FORTRAN.replace('@PC@',str(PC_IDS[pc])).replace('@RESTART@',str(restart))
    # Fixed-form continuation and source truncation must be checked.
    bad=[(i,l) for i,l in enumerate(f.splitlines(),1)
         if len(l)>72 and l[:1].lower() not in ('c','*','!')]
    if bad:raise ValueError(f'fixed-form lines exceed 72 columns: {bad[:4]}')
    if '@PC@' in f or '@RESTART@' in f:raise ValueError('unexpanded marker')
    return f


def make_fortran(pc='hybrid',restart=60,verify_htol=1e-10):
    f=make_fortran_base(pc,restart,verify_htol)
    f=replace_one(f,'      integer gs_c,gs_gauge,gs_count,gs_ios\n',
        '      integer gs_c,gs_gauge,gs_count,gs_ios\n'
        '      character*80 acc_fn\n')
    # gs_t is not the velocity error at this location: recompute directly.
    marker="      if (nid.eq.0) then\n      open(991,file='gs_mixed.dat',status='replace')\n"
    audit="""c Element-wise errors, including elements outside the eight-element patch.
      write(acc_fn,'("gs_accuracy_r",i5.5,".dat")') nid
      open(994,file=acc_fn,status='replace')
      do gs_e=1,nelv
      write(994,'(2i8,6es26.16)') lglel(gs_e),gs_slot(gs_e),
     $ sum(gs_d1(:,gs_e)**2),sum(gs_pr(:,gs_e)**2),
     $ sum(reshape(bm2(:,:,:,gs_e),(/25/))*
     $ gs_d1(:,gs_e)**2),
     $ sum(reshape(bm2(:,:,:,gs_e),(/25/))*
     $ gs_pr(:,gs_e)**2),
     $ sum((gs_x(:,gs_e,:)-gs_ref(:,gs_e,:))**2),
     $ sum(gs_ref(:,gs_e,:)**2)
      enddo
      close(994)
"""
    f=replace_one(f,marker,audit+marker)
    if any(len(l)>72 for l in f.splitlines() if l[:1].lower() not in ('c','*','!')):
        raise ValueError('fixed-form overflow')
    return f

def accuracy_report(out):
    fs=sorted(out.glob('gs_accuracy_r*.dat'))
    if len(fs)!=8:
        raise ValueError('missing accuracy rank files')
    x=np.concatenate([np.loadtxt(f,ndmin=2) for f in fs])
    if x.shape!=(6400,8) or not np.isfinite(x).all() or np.any(x[:,2:]<0):
        raise ValueError('invalid accuracy rows')
    if not np.array_equal(np.sort(x[:,0]),np.arange(1,6401)):
        raise ValueError('invalid global element coverage')
    if set(x[x[:,1]>0,0].astype(int))!=set(IDS):
        raise ValueError('wrong patch coverage')
    def summary(y):
        z=y[:,2:].sum(axis=0)
        return dict(elements=len(y),pressure_error_sq=float(z[0]),
            pressure_reference_sq=float(z[1]),
            pressure_coefficient_relative=float(np.sqrt(z[0]/max(z[1],1e-60))),
            native_bm2_weighted_pressure_relative=float(np.sqrt(z[2]/max(z[3],1e-60))),
            unassembled_velocity_coefficient_relative=float(np.sqrt(z[4]/max(z[5],1e-60))))
    report=dict(scope='bm2 metric is native full-element diagnostic, not cut-fluid physical norm',
        global_metrics=summary(x),patch=summary(x[x[:,1]>0]),
        exterior_patch=summary(x[x[:,1]==0]),
        worst_pressure_elements=[dict(element=int(r[0]),error_sq=float(r[2]))
            for r in x[np.argsort(x[:,2])[-20:][::-1]]])
    # Axisymmetric pressure norm: exterior native bm2 plus cut-aware patch
    # integration. patch_quadrature uses nondimensional coordinates; a^3
    # converts R dR dz to physical per-radian volume.
    meta=json.loads((out/'global_expected.json').read_text())['elements']
    files=sorted(out.glob('gs_pressure_r*.dat'))
    d=np.asarray([line.split() for p in files for line in p.read_text().splitlines()
                  if line.strip()],float)
    if len(files)!=8 or d.shape!=(200,4) or not np.isfinite(d).all():
        raise ValueError('bad patch pressure data')
    ep=rp=0.
    for eid in IDS:
        e=meta[str(eid)]; nodes=np.asarray(e['nodes'])
        pn=np.asarray(e['pressure_nodes']); lo=nodes.min(0); hi=nodes.max(0)
        pr=d[d[:,0]==eid]; pr=pr[np.argsort(pr[:,1])]
        if pr.shape!=(25,4) or not np.array_equal(pr[:,1],np.arange(1,26)):
            raise ValueError('bad patch pressure coverage')
        q,w=patch_quadrature(nodes,32)
        q=2*(q-lo)/(hi-lo)-1; pn=2*(pn-lo)/(hi-lo)-1
        bx=legvander(q[:,0],4)@np.linalg.inv(legvander(pn[:5,0],4))
        by=legvander(q[:,1],4)@np.linalg.inv(legvander(pn[::5,1],4))
        B=np.einsum('ni,nj->nij',by,bx).reshape(len(q),25)
        ep+=A**3*np.sum(w*(B@(pr[:,2]-pr[:,3]))**2)
        rp+=A**3*np.sum(w*(B@pr[:,3])**2)
    exterior=x[x[:,1]==0]
    report['cut_aware_pressure_norm']=dict(
        patch_error_sq=float(ep),patch_reference_sq=float(rp),
        exterior_native_error_sq=float(exterior[:,4].sum()),
        exterior_native_reference_sq=float(exterior[:,5].sum()),
        global_relative=float(np.sqrt((ep+exterior[:,4].sum())/
            max(rp+exterior[:,5].sum(),1e-60))),
        scope='patch fluid quadrature order 32 plus native exterior bm2; diagnostic, no gate relaxation')
    old=json.loads((out/'gs_audit.json').read_text())
    if old.get('mixed') is None:
        raise ValueError('missing mixed solve')
    report['matches_runtime_pressure_norm']=bool(np.isclose(
        report['global_metrics']['pressure_coefficient_relative'],
        old['mixed'][9],rtol=1e-8,atol=1e-14))
    report['original_diagnostic_pass']=old['diagnostic_pass']
    report['ready_for_time_stepping']=False
    (out/'gs_accuracy_audit.json').write_text(json.dumps(report,indent=2))
    if not report['matches_runtime_pressure_norm']:
        raise ValueError('pressure norm crosscheck failed')
    return report

def gs_manifest(src):
    manifest=src/'GS_INPUT_SHA256.txt'
    if not manifest.is_file():raise FileNotFoundError(manifest)
    hashes={}
    for line in manifest.read_text().splitlines():
        if not line.strip():continue
        digest,name=line.split(maxsplit=1)
        name=name.strip().lstrip('*')
        rel=Path(name)
        if rel.is_absolute() or '..' in rel.parts or name in hashes:
            raise ValueError(f'unsafe or duplicate manifest entry: {name}')
        p=src/rel
        if not p.is_file() or sha(p)!=digest:
            raise ValueError(f'previous GS input missing or changed: {name}')
        hashes[name]=digest
    required={'set.usr','set.par','set.slurm','SIZE','audit_snapshot.fld',
        'set.re2','set.ma2','GS_PATCH.dat','GS_MAP.dat','GS_CONFIG.dat',
        'GS_LAMB_COEFF.dat','GS_BOUNDARY.dat','global_expected.json'}
    required|={f'GO_{eid:06d}.dat' for eid in IDS}
    if not required.issubset(hashes):
        raise ValueError('previous manifest is incomplete: '+str(required-set(hashes)))
    return hashes

def active_fortran(p):
    # Fixed-form code only; remove comments/whitespace for version guards.
    ls=[l[6:72].split('!')[0] for l in p.read_text(errors='replace').splitlines()
        if len(l)>=6 and l[0] not in 'cC*!']
    return re.sub(r'\s+','',''.join(ls)).lower()

def guard_native_core(core):
    files={n:active_fortran(core/n) for n in
           ('drive1.f','drive2.f','navier6.f','hsmg.f','gmres.f')}
    if not re.search(r'if\(fintim\.ne\.0(?:\.0*)?\.or\.nsteps\.ne\.0\)callprinit',
                     files['drive1.f']):
        raise ValueError('native prinit zero-step guard differs; inspect local core '
                         'or use --pc patch (no native initialization)')
    if not all(a in files[n] for n,a in [('drive2.f','subroutineprinit'),
               ('drive2.f','callset_overlap'),('navier6.f','callhsmg_setup'),
               ('hsmg.f','subroutinehsmg_solve(e,r)'),
               ('gmres.f','callhsmg_solve(')]):
        raise ValueError('native SEMG call path differs; inspect actual core or --pc patch')
    return {n:sha(core/n) for n in files}

def pressure_patch_factor(src,out,floor_rel=1e-12):
    # Uses the exact previous 650x650 velocity-PC factor, not an
    # exact global H inverse. No pressure/operator DOF is discarded.
    with (src/'GS_PATCH.dat').open() as f:
        if int(f.readline())!=325:raise ValueError('unexpected GS patch count')
        nodes=np.asarray([list(map(float,f.readline().split())) for _ in range(325)])
        F=np.loadtxt(f).T
    if nodes.shape!=(325,2) or F.shape!=(650,650) or not np.isfinite(F).all():
        raise ValueError('invalid previous velocity patch factor')
    idx={tuple(np.round(x,9)):i for i,x in enumerate(nodes)}
    if len(idx)!=325:raise ValueError('duplicate patch nodes')
    D=np.zeros((200,650))
    meta=json.loads((src/'global_expected.json').read_text())['elements']
    for k,eid in enumerate(IDS):
        xy,p,b=read_block(src,eid)
        if np.max(abs(xy-np.asarray(meta[str(eid)]['nodes'])))>1e-12:
            raise ValueError('patch geometry changed')
        if np.max(abs(p-np.asarray(meta[str(eid)]['pressure_nodes'])))>1e-12:
            raise ValueError('pressure node geometry changed')
        i=np.array([idx[tuple(np.round(x,9))] for x in xy])
        D[25*k:25*(k+1),np.r_[i,i+325]]=b[1][3]
    # Axis rows were zeroed in the previous velocity-PC factor.
    radial_axis=325+np.flatnonzero(abs(nodes[:,1])<1e-10)
    if np.max(abs(F[radial_axis,:]))>1e-12:
        raise ValueError('velocity PC violates axis constraint')
    DF=D@F
    S=DF@DF.T
    scale=np.sqrt(np.diag(S))
    if not np.isfinite(S).all() or np.min(scale)<=0:
        raise ValueError('invalid patch Schur Gram matrix')
    Sscaled=S/scale[:,None]/scale[None,:]
    eig,Q=eigh((Sscaled+Sscaled.T)*.5)
    if eig[0]<-1e-12*eig[-1]:
        raise ValueError('patch Schur Gram has a significant negative mode')
    floor=floor_rel*eig[-1]
    P=(Q/np.sqrt(np.maximum(eig,floor))[None,:])/scale[:,None]
    whiten=P.T@S@P
    if not np.isfinite(P).all():raise ValueError('invalid pressure factor')
    # The following measures only the local approximate Schur, not global S.
    report=dict(scope='D_patch @ previous velocity-PC inverse @ D_patch.T; '
                      'not the exact global Schur matrix or inf-sup proof',
                pressure_dofs=200,operator_dofs_removed=0,
                floor_relative=floor_rel,preconditioner_floored_modes=int(np.sum(eig<floor)),
                scaled_min_eigenvalue=float(eig[0]),scaled_max_eigenvalue=float(eig[-1]),
                scaled_condition=float(eig[-1]/max(eig[0],np.finfo(float).tiny)),
                diagonal_ratio=float(np.max(np.diag(S))/np.min(np.diag(S))),
                approximate_whitening_max_error=float(np.max(abs(whiten-np.eye(200)))),
                smallest_modes=[
                    dict(eigenvalue=float(eig[j]),
                         element_fraction={str(e):float(np.sum(Q[25*k:25*(k+1),j]**2))
                                           for k,e in enumerate(IDS)})
                    for j in range(8)])
    out.mkdir(parents=True,exist_ok=True)
    with (out/'GS_PRESSURE_PATCH.dat').open('w') as f:
        f.write('200\n');np.savetxt(f,P.T,fmt='%.17e')
    (out/'gs_pressure_patch_precheck.json').write_text(json.dumps(report,indent=2))
    return report

def prepare(args):
    src=args.source.resolve();out=args.out.resolve()
    if out.exists():raise FileExistsError(f'{out}: use a new --out; never overwrite')
    if src==out or src in out.parents:raise ValueError('use a sibling output directory')
    hashes=gs_manifest(src)
    prior=json.loads((src/'gs_audit.json').read_text())
    for key in ('runtime_complete','ownership_map','masked_low_order_identity',
                'adjoint_and_compatibility','helmholtz_inverse'):
        if not prior.get('checks',{}).get(key):
            raise ValueError(f'previous diagnostic prerequisite failed: {key}')
    usr=(src/'set.usr').read_text()
    anchor='      subroutine userchk\n'
    if usr.count(anchor)!=1:raise ValueError('unexpected GS userchk layout')
    i=usr.index(anchor)
    if usr[i:].strip()!=FORTRAN.strip():
        raise ValueError('previous GS Fortran differs from the verified source; do not blindly patch')
    newf=make_fortran(args.pc,args.restart,args.verify_htol)
    core=src/'ACTIVE_CORE_BK/core'
    if not core.is_dir():raise FileNotFoundError(core)
    native=guard_native_core(core) if args.pc in ('semg','hybrid') else {}
    par=(src/'set.par').read_text()
    if not re.search(r'(?im)^\s*numSteps\s*=\s*0\s*$',par):
        raise ValueError('only zero-step diagnostic allowed')
    if not re.search(r'(?im)^\s*startFrom\s*=\s*audit_snapshot\.fld\s*$',par):
        raise ValueError('unexpected restart')
    if args.pc in ('semg','hybrid'):
        for pat in (r'(?im)^\s*solver\s*=\s*GMRES\s*$',
                    r'(?im)^\s*preconditioner\s*=\s*semg_xxt\s*$'):
            if not re.search(pat,par):raise ValueError('expected native GMRES/semg_xxt settings')
    size=(src/'SIZE').read_text()
    if not re.search(r'(?i)parameter\s*\(\s*lpmin\s*=\s*8\s*\)',size):
        raise ValueError('SIZE must already be the 8-rank version')
    if not re.search(r'(?i)lelt\s*=\s*lelg/lpmin\s*\+\s*8',size):
        raise ValueError('check rank element capacity')
    for name in ('makenek','README_Q6_Diagnostic.md'):
        if not (src/name).is_file():raise FileNotFoundError(src/name)
    sl=(src/'set.slurm').read_text()
    sl=re.sub(r'(?m)^#SBATCH\s+--(?:partition|account|qos)(?:=|\s+).*\n','',sl)
    sl=replace_one(sl,'#SBATCH --nodes=1\n',
                   '#SBATCH --account=ccmt\n#SBATCH --qos=ccmt\n#SBATCH --nodes=1\n')
    sl=replace_one(sl,'GS: constrained global inverse audit, zero CFD steps',
                   'GSR: pressure recovery, zero CFD steps')
    for key in ('#SBATCH --account=ccmt','#SBATCH --qos=ccmt',
                '#SBATCH --ntasks=8','#SBATCH --ntasks-per-node=8'):
        if sl.count(key)!=1:raise ValueError('wrong Slurm allocation '+key)
    if '--partition=ccmt' in sl or re.search(r'(?:-n|-np|--ntasks=|--ntasks-per-node=)\s*16\b',sl):
        raise ValueError('stale allocation')
    if 'GS_INPUT_SHA256.txt' not in sl or 'GS_COMPLETE' not in sl:
        raise ValueError('Slurm integrity anchors missing')
    # Preserve exact validated old inputs. Do not copy old outputs or build.
    out.mkdir()
    for name in hashes:
        dst=out/name;dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(src/name,dst)
    # In addition, preserve the old helper/config files needed by makenek.
    for p in src.iterdir():
        if not p.is_file() or (out/p.name).exists():continue
        if p.name.startswith(('gs_','GS_','GO_','slurm_','set0.f','global_')):
            continue
        if p.name in ('makenek','makefile','Makefile','STAGE12','README_Q6_Diagnostic.md') or p.suffix in (
                '.sh','.py','.box','.re2','.ma2','.map','.rea','.usr','.par','.slurm','.h','.inc','.md','.cfg','.txt'):
            shutil.copy2(p,out/p.name)
    # Some versions may have unhashed core files: preserve them but include
    # every copied core input in the new hash manifest.
    shutil.copytree(core,out/'ACTIVE_CORE_BK/core',dirs_exist_ok=True)
    (out/'set.usr').write_text(usr[:i]+newf)
    (out/'set.slurm').write_text(sl)
    (out/'GS_CONFIG.dat').write_text(
        f'{args.hmax} {args.pmax} {args.htol:.17e} {args.ptol:.17e}\n')
    patch=pressure_patch_factor(src,out,args.pressure_floor)
    config=dict(stage='2C-7C-R2',source=str(src),pc=args.pc,pc_id=PC_IDS[args.pc],
                restart=args.restart,hmax=args.hmax,pmax=args.pmax,
                htol=args.htol,verify_htol=args.verify_htol,ptol=args.ptol,
                pressure_floor=args.pressure_floor,native_core_checks=native,
                prior_input_hashes=hashes,prior_diagnostic_pass=prior.get('diagnostic_pass'),
                operator_dofs_removed=0,scope='same H,D,G,M; preconditioning only; no CFD')
    (out/'GS_RECOVERY_CONFIG.json').write_text(json.dumps(config,indent=2))
    # Keep old baseline measurements separate from current output names.
    (out/'gs_prior_audit.json').write_text(json.dumps(prior,indent=2))
    files=set(hashes)
    files|={'GS_PRESSURE_PATCH.dat','GS_RECOVERY_CONFIG.json','gs_pressure_patch_precheck.json'}
    files|={str(p.relative_to(out)) for p in (out/'ACTIVE_CORE_BK/core').rglob('*') if p.is_file()}
    files|={'makenek','README_Q6_Diagnostic.md'}
    (out/'GS_INPUT_SHA256.txt').write_text(
        ''.join(f'{sha(out/name)}  {name}\n' for name in sorted(files)))
    subprocess.run(['bash','-n',str(out/'set.slurm')],check=True)
    print(json.dumps({k:v for k,v in config.items() if k!='prior_input_hashes'},indent=2))
    print(json.dumps(patch,indent=2))
    print('READY',out)


def basis_gradient(x,nodes,n,lo=None,hi=None):
    nodes=np.asarray(nodes);x=np.asarray(x)
    lo=nodes.min(0) if lo is None else np.asarray(lo)
    hi=nodes.max(0) if hi is None else np.asarray(hi)
    q=2*(x-lo)/(hi-lo)-1
    p=2*(nodes-lo)/(hi-lo)-1
    ix=np.linalg.inv(legvander(p[:n,0],n-1))
    iy=np.linalg.inv(legvander(p[::n,1],n-1))
    bx=legvander(q[:,0],n-1)@ix
    by=legvander(q[:,1],n-1)@iy
    dx=np.column_stack([Legendre.basis(k).deriv()(q[:,0]) for k in range(n)])@ix
    dy=np.column_stack([Legendre.basis(k).deriv()(q[:,1]) for k in range(n)])@iy
    def tens(a,b):return np.einsum('ni,nj->nij',a,b).reshape(len(x),n*n)
    return tens(by,bx),tens(by,dx)*2/(hi[0]-lo[0]),tens(dy,bx)*2/(hi[1]-lo[1])

def gamma_and_gradient(x):
    r=np.linalg.norm(x,axis=1);g=r*r-1
    t=np.clip((r-1.05)/.75,0,1)
    b=t**3*(10-15*t+6*t*t)
    db=30*t*t*(1-t)**2/.75
    grad=2*(1-b)[:,None]*x+(1-g)[:,None]*db[:,None]*x/np.maximum(r,1e-30)[:,None]
    return (1-b)*g+b,grad

def correction_and_gradient(x,nodes,c):
    B,Dz,Dr=basis_gradient(x,nodes,7)
    g,dg=gamma_and_gradient(x)
    v=B@c
    u=g[:,None]*v
    grad=np.stack((g[:,None]*(Dz@c)+dg[:,0,None]*v,
                   g[:,None]*(Dr@c)+dg[:,1,None]*v),axis=2)
    return u,grad

def derivative_accuracy(out):
    """Compare the solved manufactured correction, not a Re100 CFD wall shear."""
    meta=json.loads((out/'global_expected.json').read_text())['elements']
    def rows(glob,shape):
        fs=sorted(out.glob(glob))
        if len(fs)!=8:raise ValueError('missing MPI rank dump: '+glob)
        v=np.array([l.split() for p in fs for l in p.read_text().splitlines() if l.strip()],float)
        if v.shape!=shape or not np.isfinite(v).all() or len(set(map(tuple,v[:,:2])))!=len(v):
            raise ValueError('invalid MPI rank dump: '+glob)
        return v
    d=rows('gs_field_1_r*.dat',(392,4))
    pr=rows('gs_pressure_r*.dat',(200,4))
    vals={};refs={};pres={};ge=gn=de=vol=0.;maxcoef=0.;gmax=0.
    for k,e in meta.items():
        eid=int(k);nodes=np.asarray(e['nodes'])
        v=d[d[:,0]==eid];p=pr[pr[:,0]==eid]
        v=v[np.argsort(v[:,1])];p=p[np.argsort(p[:,1])]
        if v.shape!=(49,4) or p.shape!=(25,4) or not np.array_equal(v[:,1],np.arange(1,50)) or not np.array_equal(p[:,1],np.arange(1,26)):
            raise ValueError('bad local row order')
        vals[eid]=v[:,2:];refs[eid]=manufactured_nodes(nodes);pres[eid]=p[:,2:]
        maxcoef=max(maxcoef,float(np.max(abs(vals[eid]-refs[eid]))))
        x,w=patch_quadrature(nodes,24)
        u,grad=correction_and_gradient(x,nodes,vals[eid]-refs[eid])
        ur,gr=correction_and_gradient(x,nodes,refs[eid])
        # 3D axisymmetric vector gradient includes the hoop component.
        hoop=u[:,1]/x[:,1];hoopr=ur[:,1]/x[:,1]
        err2=np.sum(grad*grad,axis=(1,2))+hoop*hoop
        ref2=np.sum(gr*gr,axis=(1,2))+hoopr*hoopr
        div=grad[:,0,0]+grad[:,1,1]+hoop
        ge+=np.sum(w*err2);gn+=np.sum(w*ref2);de+=np.sum(w*div*div);vol+=np.sum(w)
        gmax=max(gmax,float(np.max(np.sqrt(err2)))/A)
    mu,w=leggauss(384)
    normal=np.column_stack((mu,np.sqrt(1-mu*mu)))
    tangent=np.column_stack((-normal[:,1],normal[:,0]))
    def ring(radius):
        x=radius*normal
        pe=np.zeros(len(x));pref=np.zeros(len(x))
        gd=np.zeros((len(x),2,2));gr=np.zeros_like(gd)
        done=np.zeros(len(x),bool)
        for eid in sorted(vals):
            e=meta[str(eid)];nodes=np.asarray(e['nodes'])
            lo,hi=nodes.min(0),nodes.max(0)
            take=(~done)&np.all((x>=lo-1e-10)&(x<=hi+1e-10),axis=1)
            if not np.any(take):continue
            _,gd[take]=correction_and_gradient(x[take],nodes,vals[eid]-refs[eid])
            _,gr[take]=correction_and_gradient(x[take],nodes,refs[eid])
            P,_,_=basis_gradient(x[take],np.asarray(e['pressure_nodes']),5,lo,hi)
            pe[take]=P@(pres[eid][:,0]-pres[eid][:,1]);pref[take]=P@pres[eid][:,1]
            done[take]=True
        if not done.all():raise ValueError('ring outside patch')
        return gd,gr,pe,pref
    def rms(x):
        return float(np.sqrt(np.sum(w*np.asarray(x)**2)/2))
    def rel(e,r):
        return float(np.sqrt(np.sum(w*e)/max(np.sum(w*r),1e-60)))
    gd,gr,pe,pr=ring(1.)
    # Same physical normal used on both reconstructed/reference corrections.
    sd=1e-4/A*np.einsum('ni,nij,nj->n',tangent,gd+gd.transpose(0,2,1),normal)
    sr=1e-4/A*np.einsum('ni,nij,nj->n',tangent,gr+gr.transpose(0,2,1),normal)
    gq,grq,pq,prq=ring(1.14)
    return dict(scope='manufactured correction error, frozen Lamb cancels; not BF or Re100 accuracy',
        local_vector_gradient_L2_relative=float(np.sqrt(ge/max(gn,1e-60))),
        local_strong_divergence_error_rms_per_s=float(np.sqrt(de/vol)/A),
        max_local_gradient_error_per_s=gmax,
        max_abs_patch_coefficient_error=maxcoef,
        wall_shear_correction_error_rms_Pa=rms(sd),
        wall_shear_correction_ref_rms_Pa=rms(sr),
        wall_shear_correction_relative_error=rel(sd*sd,sr*sr),
        wall_pressure_correction_error_rms=rms(pe),
        wall_pressure_correction_ref_rms=rms(pr),
        wall_pressure_correction_relative_error=rel(pe*pe,pr*pr),
        extraction_pressure_correction_error_rms=rms(pq),
        extraction_pressure_correction_ref_rms=rms(prq),
        extraction_pressure_correction_relative_error=rel(pq*pq,prq*prq),
        extraction_gradient_relative_error=rel(np.sum(gq*gq,axis=(1,2)),
                                               np.sum(grq*grq,axis=(1,2))),
        surface_quadrature_order=384,volume_quadrature_order=24)


def recovery_analyze(args):
    # Reuse the original actual H/mixed/projection/reconstruction criteria.
    # Base analyzer exits 2 on failure, but always writes its audit.
    try:analyze(args)
    except SystemExit as e:
        if e.code!=2:raise
    out=args.out
    report=json.loads((out/'gs_audit.json').read_text())
    cfg=json.loads((out/'GS_RECOVERY_CONFIG.json').read_text())
    def trace(name,n):
        p=out/name
        if not p.is_file() or p.stat().st_size==0:return None
        try:
            x=np.loadtxt(p,ndmin=2)
            if x.shape[1]!=n or not np.isfinite(x).all():raise ValueError('bad trace')
            return x
        except Exception as e:
            report.setdefault('trace_errors',{})[name]=str(e);return None
    setup=trace('gs_ppc_setup.dat',7);gauge=trace('gs_ppc_gauge.dat',3)
    inner=trace('gs_inner_trace.dat',6);outer=trace('gs_outer_trace.dat',5)
    ppc=trace('gs_ppc_trace.dat',6)
    mode=cfg['pc_id']
    recovery_checks={}
    recovery_checks['pc_setup']=bool(setup is not None and setup.shape==(3,7)
         and np.all(setup[:,0]==mode) and np.all(setup[:,1]==cfg['restart'])
         and np.array_equal(setup[:,6],[0,1,2])
         and np.array_equal(setup[0,2:6],setup[2,2:6])
         and (np.all(setup[1,2:5]==0) if mode in (1,2)
              else np.array_equal(setup[0,2:6],setup[1,2:6])))
    recovery_checks['native_gauge_consistency']=bool(gauge is not None and gauge.shape==(1,3)
         and gauge[0,0]==mode and report.get('preflight') is not None
         and gauge[0,1]==report['preflight'][2]
         and (mode not in (1,2) or gauge[0,1]==gauge[0,2]))
    phase_summary={}
    for phase in (1,2):
        it=None if inner is None else inner[inner[:,0]==phase]
        ot=None if outer is None else outer[outer[:,0]==phase]
        pc=None if ppc is None else ppc[ppc[:,0]==phase]
        rt=None if it is None else it[it[:,1]==1]
        ar=None if it is None else it[it[:,1]==0]
        name='mixed' if phase==1 else 'projection'
        phase_summary[name]=dict(
            inner_solves=0 if it is None else len(it),
            inner_failures=None if it is None else int(np.sum(it[:,5]!=1)),
            inner_iterations_mean=None if it is None or not len(it) else float(np.mean(it[:,2])),
            inner_max_relative_residual=None if it is None or not len(it) else float(np.max(it[:,4])),
            verified_S_calls=0 if rt is None else len(rt),
            arnoldi_S_calls=0 if ar is None else len(ar),
            pc_calls=0 if pc is None else len(pc),
            final_iteration=None if ot is None or not len(ot) else int(ot[-1,1]),
            last_true_relative_residual=None if ot is None or not len(ot) else float(ot[-1,3]),
            last_estimated_relative_residual=None if ot is None or not len(ot) else float(ot[-1,2]),
            last_normalized_sum_defect=None if ot is None or not len(ot) else float(ot[-1,4]))
        recovery_checks[name+'_pressure_trace']=bool(
            it is not None and len(it)>0 and np.all(it[:,5]==1)
            and np.all(it[:,4]<=it[:,3]*(1+1e-10))
            and ar is not None and len(ar)>0
            and rt is not None and len(rt)>0
            and np.all(rt[:,3]<=cfg['verify_htol']*(1+1e-12))
            and pc is not None and len(pc)>0 and np.all(pc[:,5]==1)
            and ot is not None and len(ot)>0
            and np.all(np.diff(ot[:,1])>0)
            and ot[-1,3]<=cfg['ptol']
            and (phase!=2 or ot[-1,4]<=5e-7))
    try:
        report['derivative_accuracy']=derivative_accuracy(out)
        d=report['derivative_accuracy']
        recovery_checks['manufactured_gradient_and_traction']=bool(
            d['local_vector_gradient_L2_relative']<=1e-3
            and d['wall_shear_correction_relative_error']<=1e-2
            and d['wall_pressure_correction_relative_error']<=1e-2
            and d['extraction_pressure_correction_relative_error']<=1e-3
            and d['extraction_gradient_relative_error']<=1e-3)
    except Exception as e:
        report['derivative_accuracy_error']=str(e)
        recovery_checks['manufactured_gradient_and_traction']=False
    report['derivative_targets']={'local_vector_gradient_L2_relative':1e-3,
        'wall_shear_correction_relative_error':1e-2,
        'wall_pressure_correction_relative_error':1e-2,
        'extraction_pressure_correction_relative_error':1e-3,
        'extraction_gradient_relative_error':1e-3}
    report['recovery_config']={k:v for k,v in cfg.items() if k!='prior_input_hashes'}
    report['pressure_phase_summary']=phase_summary
    report['recovery_checks']=recovery_checks
    report['diagnostic_pass']=bool(report['diagnostic_pass'] and all(recovery_checks.values()))
    report['ready_for_time_stepping']=False
    report['notes']+=' Pressure PC changes do not alter H,D,G,M; ' \
                    'successful frozen algebraic diagnostics are not temporal CFD validation.'
    (out/'gs_recovery_audit.json').write_text(json.dumps(report,indent=2))
    # Preserve one consistent final gate in both files.
    (out/'gs_audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    if not report['diagnostic_pass']:raise SystemExit(2)


def surface(out,stage):
    meta=json.loads((out/'global_expected.json').read_text())['elements']
    files=sorted(out.glob(f'gs_field_{stage}_r*.dat'))
    if len(files)!=8:raise ValueError('missing rank field dumps')
    rows=[line.split() for f in files for line in f.read_text().splitlines() if line.strip()]
    d=np.asarray(rows,float)
    if d.shape!=(392,4) or not np.isfinite(d).all() or len(set(map(tuple,d[:,:2])))!=392:
        raise ValueError('bad field dump')
    values={int(e):d[d[:,0]==int(e)][np.argsort(d[d[:,0]==int(e),1]),2:] for e in meta}
    if any(v.shape!=(49,2) for v in values.values()):raise ValueError('bad element coverage')
    coeff=np.loadtxt(out/'GS_LAMB_COEFF.dat')
    mu,w=leggauss(384)
    def sample(mu,rad,vals=values):
        st=np.sqrt(np.maximum(0,1-mu*mu));pts=rad*np.column_stack([mu,st])
        vel=np.zeros((len(mu),2))
        for i,pt in enumerate(pts):
            for key,e in meta.items():
                nodes=np.asarray(e['nodes']);lo=nodes.min(0);hi=nodes.max(0)
                if np.any(pt<lo-1e-10) or np.any(pt>hi+1e-10):continue
                ref=2*(pt-lo)-1
                bx=legvander(ref[0],6)[0]@np.linalg.inv(legvander(2*(nodes[:7,0]-lo[0])-1,6))
                by=legvander(ref[1],6)[0]@np.linalg.inv(legvander(2*(nodes[::7,1]-lo[1])-1,6))
                vel[i]=np.outer(by,bx).ravel()@vals[int(key)]
                break
            else:raise ValueError('surface point outside patch')
        s=np.linalg.norm(pts,axis=1);g=s*s-1
        blend=np.clip((s-1.05)/.75,0,1);blend=blend**3*(10-15*blend+6*blend**2)
        gamma=(1-blend)*g+blend
        return vel, gamma[:,None]*vel,pts
    v,cor,pts=sample(mu,1.)
    L=lamb(A*pts,coeff,A,1e-4,1.)[:,:2]
    u=L+cor
    st=np.sqrt(1-mu*mu);un=u[:,0]*mu+u[:,1]*st;ut=-u[:,0]*st+u[:,1]*mu
    mse=np.sum(w[:,None]*np.column_stack([un,ut])**2,axis=0)/2
    _,off,_=sample(mu,1.001)
    vp,cp,pp=sample(np.array([-1.,0.,1.]),1.)
    lp=lamb(A*pp,coeff,A,1e-4,1.)[:,:2]
    report=dict(scope='offline reconstruction using runtime solved correction and frozen N13 Lamb; not CFD physical solution',
       normal_rms=float(np.sqrt(mse[0])),tangent_rms=float(np.sqrt(mse[1])),
       normal_mse=float(mse[0]),tangent_mse=float(mse[1]),normal_L2=float(np.sqrt(mse[0]*4*np.pi*A*A)),
       tangent_L2=float(np.sqrt(mse[1]*4*np.pi*A*A)),normal_max=float(np.max(abs(un))),tangent_max=float(np.max(abs(ut))),
       correction_trace_max=float(np.max(abs(cor))),coefficient_trace_max=float(np.max(abs(v))),
       offwall_correction_rms=float(np.sqrt(np.sum(w*np.sum(off**2,axis=1))/2)),
       poles_equator_velocity=(lp+cp).tolist())
    if stage==1:
        refvalues={int(k):manufactured_nodes(np.asarray(e['nodes'])) for k,e in meta.items()}
        _,cq,_=sample(mu,1.14)
        _,qr,_=sample(mu,1.14,refvalues)
        eq=np.sum(w*np.sum((cq-qr)**2,axis=1))/2
        nq=np.sum(w*np.sum(qr**2,axis=1))/2
        report.update(extraction_correction_RMS_error=float(np.sqrt(eq)),
                      extraction_correction_relative_error=float(np.sqrt(eq/max(nq,1e-60))))
        report.update(local_accuracy(out,meta,values,refvalues))
    return report

def analyze(args):
    out=args.out
    report=dict(scope='global homogeneous correction / manufactured algebraic solve; zero CFD steps',ready_for_time_stepping=False)
    def read(name,shape):
        p=out/name
        if not p.exists():return None
        try:
            a=np.loadtxt(p)
            if a.shape!=shape or not np.isfinite(a).all():raise ValueError('invalid shape or nonfinite')
            return a.tolist()
        except Exception as e:
            report.setdefault('invalid_files',{})[name]=str(e);return None
    report['completion']=read('GS_COMPLETE',(4,))
    report['map_audit']=read('gs_map_audit.dat',(3,))
    report['identity']=read('gs_identity.dat',(2,4))
    report['preflight']=read('gs_preflight.dat',(7,))
    # mixed-length rows are intentional in Helmholtz file.
    try:
        h=[list(map(float,line.split())) for line in (out/'gs_helmholtz.dat').read_text().splitlines()]
        if list(map(len,h))!=[3,6] or not all(np.isfinite(a).all() for a in h):raise ValueError('invalid H report')
        report['helmholtz']=h
    except Exception as e:report['helmholtz']=None;report['helmholtz_error']=str(e)
    report['predictor']=read('gs_predictor.dat',(3,))
    report['mixed']=read('gs_mixed.dat',(13,))
    report['projection']=read('gs_projection.dat',(8,))
    owners={}
    for f in sorted(out.glob('gs_owner_r*.dat')):
        owners[f.name]=[int(x) for x in f.read_text().split()]
    report['owners']=owners
    for stage in (1,2):
        if list(out.glob(f'gs_field_{stage}_r*.dat')):
            try:report[f'surface_{stage}']=surface(out,stage)
            except Exception as e:report[f'surface_{stage}_error']=str(e)
    cfg=np.loadtxt(out/'GS_CONFIG.dat');htol,ptol=cfg[2:4]
    c=report['completion'];m=report['map_audit'];i=report['identity'];pf=report['preflight']
    h=report['helmholtz'];p=report['predictor'];s=report['mixed'];pr=report['projection']
    flags={}
    flags['runtime_complete']=bool(c and abs(c[0]-.8)<1e-9 and c[1:3]==[8,6400])
    flags['ownership_map']=bool(m and m[0]==8 and max(m[1:])<1e-8 and len(owners)==8 and sorted(x for v in owners.values() for x in v)==list(IDS))
    flags['masked_low_order_identity']=bool(i and i[0][0]==1 and i[1][0]==2 and max(i[0][1:])<1e-8)
    flags['adjoint_and_compatibility']=bool(pf and pf[0]<1e-8 and pf[2] in (0,1) and (pf[2]==0 or (pf[3]<1e-9 and pf[1]<1e-8)) and pf[5]<1e-6 and pf[6]<1e-6)
    flags['helmholtz_inverse']=bool(h and h[1][2]==1 and h[1][1]<=htol and h[1][3]<=1e-5 and h[1][5]<=1e-5)
    flags['mixed_solve']=bool(p and p[2]==1 and s and s[2]==1 and s[4]==1 and s[1]<=ptol and s[3]<=htol and s[5]<=max(5*ptol,1e-7) and s[6]<=max(10*htol,1e-8) and s[8]<=1e-5 and s[9]<=1e-3 and s[11]<=1e-5)
    flags['zero_divergence_projection']=bool(pr and pr[2]==1 and pr[4]==1 and pr[1]<=ptol and pr[3]<=htol and pr[5]<=max(5*ptol,1e-7) and max(abs(pr[6]),abs(pr[7]))/(A*A)<=1e-6)
    for stage in (1,2):
        q=report.get(f'surface_{stage}')
        flags[f'surface_{stage}']=bool(q and max(q['normal_rms'],q['tangent_rms'])<=1e-12 and max(q['normal_max'],q['tangent_max'])<=1e-10)
    q=report.get('surface_1')
    flags['local_manufactured_accuracy']=bool(q and q.get('local_velocity_L2_relative',1.)<=1e-5 and q.get('local_pressure_L2_relative',1.)<=1e-3 and q.get('extraction_correction_relative_error',1.)<=1e-4)
    if pr:
        report['projection_flux_physical_m3_s']={'integrated_divergence':2*np.pi*pr[6],'independent_outer_boundary':2*np.pi*pr[7]}
    report['metric_columns']={
        'completion':['time','mpi_ranks','global_elements','elapsed_s'],
        'identity':['probe_id','local_H_relative','local_G_relative','local_D_relative'],
        'map_audit':['patch_elements','geometry_mask_max_error','copy_weight_error'],
        'preflight':['adjoint_relative','G1_over_Gp_norm','constant_null_removed','target_constant_compatibility_relative','native_G1_over_Gp_norm','hybrid_native_constant_gradient_defect_relative','manufactured_boundary_flux_defect_over_a2'],
        'helmholtz_diagonal':['iterations','true_residual_relative','converged'],
        'helmholtz_patch':['iterations','true_residual_relative','converged','H_energy_error_relative','coefficient_error_relative','physical_velocity_L2_error_relative'],
        'predictor':['iterations','true_residual_relative','converged'],
        'mixed':['outer_iterations','outer_residual_relative','outer_converged','correction_H_residual_relative','correction_H_converged','full_divergence_defect_relative_to_Schur_rhs','momentum_defect_relative','coefficient_error_relative','H_energy_error_relative','pressure_error_relative','integrated_divergence_per_radian','physical_velocity_L2_error_relative','independent_boundary_flux_per_radian'],
        'projection':['outer_iterations','outer_residual_relative','outer_converged','correction_H_residual_relative','correction_H_converged','full_divergence_relative_to_initial','integrated_divergence_per_radian','independent_boundary_flux_per_radian']}
    report['checks']=flags
    report['diagnostic_pass']=all(flags.values())
    report['notes']='High-order identity is descriptive: consistent full-element mass differs from native collocation. Pressure gauge is removed only if native constant mode is null and enriched constant mode passes consistency. No cage mask, no coefficient feedback, no temporal lifting.'
    (out/'gs_audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    if not report['diagnostic_pass']:raise SystemExit(2)

def collect(args):
    out=args.out;archive=out.parent/(out.name+'_RESULTS.tar.gz')
    with tarfile.open(archive,'w:gz') as t:
        for p in out.iterdir():
            if p.is_file() and (p.name.startswith(('gs_','GS_','GO_','slurm_','global_')) or p.name in ('set.usr','set.par','set.slurm','SIZE','source_hashes.json')):
                t.add(p,arcname=str(Path(out.name)/p.name))
    print(archive)


# Stage 2C-7D: quadrature square-root action, with independent optional
# velocity/pressure PC rebuilding. All 625 admissible patch velocity and
# 200 patch pressure DOFs retained. No change of approximation space.
from scipy.linalg import qr, svd
QR_MODES=('dense','qr-h','qr-all','qr-all-pc')
qr_mode='qr-all'
qr_pc_floor=1e-12

def qr_blocks(src, order=24):
    meta=json.loads((src/'global_expected.json').read_text())
    if meta['order']!=order or meta['measure']!='R dz dR; physical units; no 2pi' or meta['viscosity_form']!='vector Laplacian':
        raise ValueError('unexpected GO quadrature or viscosity form')
    blocks={}; reports={}
    def upper(b):
        return qr(b,mode='r',check_finite=True)[0][:b.shape[1],:]
    for eid in IDS:
        x,p,b=read_block(src,eid)
        q,w=patch_quadrature(x,order)
        B,Z,R=basis_gradient(q,x,7)
        g,dg=gamma_and_gradient(q)
        V=g[:,None]*B
        Z=g[:,None]*Z+dg[:,0,None]*B
        R=g[:,None]*R+dg[:,1,None]*B
        W=np.sqrt(w[:,None])
        U=W*V*A**1.5
        J=W*Z*np.sqrt(A); K=W*R*np.sqrt(A)
        L=W*V/q[:,1,None]*np.sqrt(A)
        mask=x[:,1]>1e-10
        # Axis radial basis columns are inadmissible; zero only these.
        L[:,~mask]=0
        E=np.vstack([np.sqrt(75000)*U,.01*J,.01*K])
        Hz=upper(E)
        Er=np.vstack([E,.01*L]); Er[:,~mask]=0
        Hr=upper(Er)
        RM=upper(U)
        P=W*tensor_basis(q,p,5)
        Q,RP=qr(P,mode='economic')
        C=Q.T@np.c_[W*Z*A*A,W*(R+V/q[:,1,None])*A*A]
        C[:,49+np.flatnonzero(~mask)]=0
        H0=75000*b[1][0]+1e-4*b[1][1]
        H1=75000*b[1][0]+1e-4*b[1][2]
        mm=np.r_[np.ones(49,dtype=bool),mask]
        def rel(a,b): return float(np.linalg.norm(a-b)/np.linalg.norm(b))
        ix=np.ix_(mask,mask)
        errs=dict(H_z=rel(Hz.T@Hz,H0),
                  H_r_active=rel((Hr.T@Hr)[ix],H1[ix]),
                  M=rel(RM.T@RM,b[1][0]),
                  D_active=rel((RP.T@C)[:,mm],b[1][3][:,mm]))
        if max(errs.values())>1e-10:
            raise ValueError(f'GO factorization mismatch E{eid}: {errs}')
        sz=svd(Hz,compute_uv=False)
        sr=svd(Hr[:,mask],compute_uv=False)
        sp=svd(RP,compute_uv=False)
        if min(sz[-1],sr[-1],sp[-1])<=0: raise ValueError('zero singular value')
        reports[str(eid)]=dict(relative_block_errors=errs,
            H_z_factor_condition=float(sz[0]/sz[-1]),
            H_r_active_factor_condition=float(sr[0]/sr[-1]),
            pressure_L2_factor_condition=float(sp[0]/sp[-1]),
            dense_H_z_min_eigenvalue=float(np.linalg.eigvalsh((H0+H0.T)*.5)[0]),
            dense_H_z_max_eigenvalue=float(np.linalg.eigvalsh((H0+H0.T)*.5)[-1]),
            active_radial_columns=int(mask.sum()))
        blocks[eid]=(x,p,Hz,Hr,RM,RP,C)
    return blocks,reports

def qr_export(src,out,mode,pc_floor):
    blocks,rep=qr_blocks(src)
    with (out/'GS_QR_FACTORS.dat').open('w') as f:
        f.write('8\n')
        for eid in IDS:
            f.write(f'{eid}\n')
            for a in blocks[eid][2:]:
                np.savetxt(f,a.T,fmt='%.17e')
    with (src/'GS_PATCH.dat').open() as f:
        if int(f.readline())!=325: raise ValueError('patch node count')
        nodes=np.array([list(map(float,f.readline().split())) for _ in range(325)])
        F0=np.loadtxt(f).T
    idx={tuple(np.round(x,9)):i for i,x in enumerate(nodes)}
    E=np.zeros((8*98,650)); maps={}
    for k,e in enumerate(IDS):
        x,p,Z,R,M,P,C=blocks[e]
        ii=np.array([idx[tuple(np.round(v,9))] for v in x])
        maps[e]=np.r_[ii,ii+325]
        E[k*98:k*98+49,ii]=Z
        E[k*98+49:(k+1)*98,ii+325]=R
    free=np.ones(650,dtype=bool); free[325+np.flatnonzero(abs(nodes[:,1])<1e-10)]=False
    if free.sum()!=625: raise ValueError('unexpected free patch count')
    B=E[:,free]; scale=np.linalg.norm(B,axis=0)
    if np.min(scale)<=0: raise ValueError('zero patch scale')
    U,ss,Vh=svd(B/scale,full_matrices=False,check_finite=True)
    if ss[-1]<=0: raise ValueError('zero assembled singular value')
    # Optional PC regularization only. Keep all columns.
    sf=np.maximum(ss,np.sqrt(pc_floor)*ss[0])
    F=np.zeros((650,650))
    F[np.ix_(free,free)]=(Vh.T/sf[None,:])/scale[:,None]
    EF=E@F[:,free]
    pc_report=dict(active_velocity_dofs=int(free.sum()),operator_dofs_removed=0,
                   scaled_factor_condition=float(ss[0]/ss[-1]),
                   scaled_factor_min_singular=float(ss[-1]),
                   scaled_factor_max_singular=float(ss[0]),
                   scaled_H_condition_estimate=float((ss[0]/ss[-1])**2),
                   velocity_pc_floor_relative=pc_floor,
                   pc_floored_modes=int(np.sum(ss<np.sqrt(pc_floor)*ss[0])),
                   new_factor_whitening_error=float(np.max(abs(EF.T@EF-np.eye(625)))),
                   expected_floor_diagonal_min=float(np.min((ss/sf)**2)),
                   new_factor_floor_target_error=float(np.max(abs(
                       EF.T@EF-np.diag((ss/sf)**2)))),
                   old_factor_norm=float(np.linalg.norm(F0)),
                   new_factor_norm=float(np.linalg.norm(F)))
    # Pressure-PC comparison with chosen velocity factor, using the
    # same factored D. Only qr-all-pc writes replacement PCs.
    chosen=F if mode=='qr-all-pc' else F0
    DF=np.vstack([blocks[e][5].T@(blocks[e][6]@chosen[maps[e],:]) for e in IDS])
    ps=np.linalg.norm(DF,axis=1)
    if np.min(ps)<=0: raise ValueError('zero pressure scale')
    PU,pv,_=svd(DF/ps[:,None],full_matrices=False)
    if pv[-1]<=0: raise ValueError('zero pressure singular value')
    pc_report['pressure_scaled_factor_condition']=float(pv[0]/pv[-1])
    if mode=='qr-all-pc':
        # Match the existing pressure-PC floor, only change construction.
        pr_floor=json.loads((out/'gs_pressure_patch_precheck.json').read_text())['floor_relative']
        pf=np.maximum(pv,np.sqrt(pr_floor)*pv[0])
        PP=(PU/pf[None,:])/ps[:,None]
        T=PP.T@DF
        pc_report['pressure_pc_floored_modes']=int(np.sum(pv<np.sqrt(pr_floor)*pv[0]))
        pc_report['pressure_pc_whitening_error']=float(np.max(abs(T@T.T-np.eye(200))))
        with (out/'GS_PATCH.dat').open('w') as f:
            f.write('325\n');np.savetxt(f,nodes,fmt='%.17e');np.savetxt(f,F.T,fmt='%.17e')
        with (out/'GS_PRESSURE_PATCH.dat').open('w') as f:
            f.write('200\n');np.savetxt(f,PP.T,fmt='%.17e')
        # Old precheck pertains to old PC; save separately, replace report.
        old=out/'gs_pressure_patch_precheck.json'
        shutil.copy2(old,out/'gs_pressure_patch_precheck_prior.json')
        old.write_text(json.dumps(dict(scope='QR factored D and SVD velocity PC, local approximation',
            pressure_dofs=200,operator_dofs_removed=0,floor_relative=pr_floor,
            preconditioner_floored_modes=pc_report['pressure_pc_floored_modes'],
            scaled_min_eigenvalue=float(pv[-1]**2),scaled_max_eigenvalue=float(pv[0]**2),
            scaled_condition=float((pv[0]/pv[-1])**2),
            diagonal_ratio=float((ps.max()/ps.min())**2),
            approximate_whitening_max_error=pc_report['pressure_pc_whitening_error']),indent=2))
    report=dict(stage='2C-7D',mode=mode,quadrature=24,operator_dofs_removed=0,
                formulation='same quadrature bilinear forms; stable QR evaluation, not bitwise same dense matrices',
                velocity_pc_rebuilt=mode=='qr-all-pc',
                elements=rep,patch=pc_report)
    (out/'gs_qr_precheck.json').write_text(json.dumps(report,indent=2))
    return report

QR_FORTRAN=r"""
      subroutine gs_qr_init
      include 'SIZE'
      include 'TOTAL'
      real qhz(49,49,8),qhr(49,49,8),qm(49,49,8)
      real qp(25,25,8),qc(25,98,8)
      common /gs_qr_real/ qhz,qhr,qm,qp,qc
      save /gs_qr_real/
      integer qr_k,qr_j,qr_n,qr_id,qr_ids(8)
      data qr_ids /71,72,73,74,231,232,233,234/
      open(978,file='GS_QR_FACTORS.dat',status='old')
      read(978,*) qr_n
      if (qr_n.ne.8) call exitt
      do qr_k=1,8
      read(978,*) qr_id
      if (qr_id.ne.qr_ids(qr_k)) call exitt
      do qr_j=1,49
      read(978,*) qhz(:,qr_j,qr_k)
      enddo
      do qr_j=1,49
      read(978,*) qhr(:,qr_j,qr_k)
      enddo
      do qr_j=1,49
      read(978,*) qm(:,qr_j,qr_k)
      enddo
      do qr_j=1,25
      read(978,*) qp(:,qr_j,qr_k)
      enddo
      do qr_j=1,98
      read(978,*) qc(:,qr_j,qr_k)
      enddo
      enddo
      close(978)
      if (nid.eq.0) then
      open(978,file='gs_qr_loaded.dat',status='replace')
      write(978,*) 8,@QR_MODE@
      close(978)
      endif
      return
      end
      subroutine gs_qr_h(k,v,w)
      integer k
      real qhz(49,49,8),qhr(49,49,8),qm(49,49,8)
      real qp(25,25,8),qc(25,98,8)
      common /gs_qr_real/ qhz,qhr,qm,qp,qc
      save /gs_qr_real/
      real v(98),w(98),t(49)
      t=matmul(qhz(:,:,k),v(1:49))
      w(1:49)=matmul(transpose(qhz(:,:,k)),t)
      t=matmul(qhr(:,:,k),v(50:98))
      w(50:98)=matmul(transpose(qhr(:,:,k)),t)
      return
      end
      subroutine gs_qr_m(k,v,w)
      integer k
      real qhz(49,49,8),qhr(49,49,8),qm(49,49,8)
      real qp(25,25,8),qc(25,98,8)
      common /gs_qr_real/ qhz,qhr,qm,qp,qc
      save /gs_qr_real/
      real v(49),w(49),t(49)
      t=matmul(qm(:,:,k),v)
      w=matmul(transpose(qm(:,:,k)),t)
      return
      end
      subroutine gs_qr_d(k,v,w)
      integer k
      real qhz(49,49,8),qhr(49,49,8),qm(49,49,8)
      real qp(25,25,8),qc(25,98,8)
      common /gs_qr_real/ qhz,qhr,qm,qp,qc
      save /gs_qr_real/
      real v(98),w(25),t(25)
      t=matmul(qc(:,:,k),v)
      w=matmul(transpose(qp(:,:,k)),t)
      return
      end
      subroutine gs_qr_g(k,v,w)
      integer k
      real qhz(49,49,8),qhr(49,49,8),qm(49,49,8)
      real qp(25,25,8),qc(25,98,8)
      common /gs_qr_real/ qhz,qhr,qm,qp,qc
      save /gs_qr_real/
      real v(25),w(98),t(25)
      t=matmul(qp(:,:,k),v)
      w=matmul(transpose(qc(:,:,k)),t)
      return
      end
      subroutine gs_outer_abort(qr_phase,qr_iter,qr_why,qr_res)
      include 'SIZE'
      include 'TOTAL'
      integer qr_phase,qr_iter,qr_why
      real qr_res
      if (nid.eq.0) then
      open(977,file='gs_outer_abort.dat',status='unknown',
     $ position='append')
      write(977,*) qr_phase,qr_iter,qr_why,qr_res
      close(977)
      endif
      return
      end

      subroutine gs_qr_action_audit
      include 'SIZE'
      include 'TOTAL'
      real gs_hb(98,98,2,8),gs_db(25,98,2,8)
      real gs_factor(650,650),gs_diag(49,lelv,2)
      real gs_mb(49,49,8),gs_fluxw(49,lelv,2)
      real gs_maskv(49,lelv,2),gs_h1(49,lelv)
      real gs_h2(49,lelv),gs_zero(49,lelv)
      integer gs_slot(lelv),gs_map(49,lelv)
      integer gs_hmax,gs_pmax
      real gs_tol,gs_ptol
      common /gs_real/ gs_hb,gs_db,gs_factor,gs_diag,gs_mb,
     $ gs_maskv,gs_h1,gs_h2,gs_zero,gs_tol,gs_ptol,gs_fluxw
      common /gs_int/ gs_slot,gs_map,gs_hmax,gs_pmax
      save /gs_real/,/gs_int/
      integer qr_e,qr_k,qr_i,qr_ct,qr_j
      real qr_v(98),qr_msk(98),qr_a(98),qr_b(98)
      real qr_p(25),qr_d(25),qr_f(25),qr_r(49),qr_t(49)
      real qr_err(4)
      qr_err=0.d0
      qr_ct=0
      do qr_e=1,nelv
      qr_k=gs_slot(qr_e)
      if (qr_k.eq.0) cycle
      qr_ct=qr_ct+1
      qr_msk(1:49)=gs_maskv(:,qr_e,1)
      qr_msk(50:98)=gs_maskv(:,qr_e,2)
      do qr_i=1,98
      qr_v(qr_i)=sin(0.173d0*qr_i)*qr_msk(qr_i)
      enddo
      do qr_i=1,25
      qr_p(qr_i)=cos(0.317d0*qr_i)
      enddo
      call gs_qr_h(qr_k,qr_v,qr_a)
      qr_b=matmul(gs_hb(:,:,2,qr_k),qr_v)
      qr_err(1)=max(qr_err(1),
     $ maxval(abs((qr_a-qr_b)*qr_msk))/
     $ max(maxval(abs(qr_b*qr_msk)),1.d-30))
      call gs_qr_d(qr_k,qr_v,qr_d)
      qr_f=matmul(gs_db(:,:,2,qr_k),qr_v)
      qr_err(2)=max(qr_err(2),maxval(abs(qr_d-qr_f))/
     $ max(maxval(abs(qr_f)),1.d-30))
      call gs_qr_g(qr_k,qr_p,qr_a)
      qr_b=matmul(transpose(gs_db(:,:,2,qr_k)),qr_p)
      qr_err(3)=max(qr_err(3),
     $ maxval(abs((qr_a-qr_b)*qr_msk))/
     $ max(maxval(abs(qr_b*qr_msk)),1.d-30))
      call gs_qr_m(qr_k,qr_v(1),qr_r)
      qr_t=matmul(gs_mb(:,:,qr_k),qr_v(1:49))
      qr_err(4)=max(qr_err(4),maxval(abs(qr_r-qr_t))/
     $ max(maxval(abs(qr_t)),1.d-30))
      enddo
      qr_ct=iglsum(qr_ct,1)
      do qr_j=1,4
      qr_err(qr_j)=glmax(qr_err(qr_j),1)
      enddo
      if (nid.eq.0) then
      open(975,file='gs_qr_action.dat',status='replace')
      write(975,*) qr_ct,qr_err
      close(975)
      endif
      if (qr_ct.ne.8.or.maxval(qr_err).gt.1.d-9) call exitt
      return
      end
"""

# Keep original source anchor verification; wrap generator and prepare.
r2_make_fortran=make_fortran
r2_prepare=prepare
def make_fortran(pc='hybrid',restart=60,verify_htol=1e-10):
    f=r2_make_fortran(pc,restart,verify_htol)
    f=replace_one(f,'      call gs_init\n','      call gs_init\n      call gs_qr_init\n'
        '      call gs_qr_action_audit\n')
    if qr_mode!='dense':
        f=replace_one(f,'      gs_w=matmul(gs_hb(:,:,gs_mode,gs_k),gs_v)\n',
            '      if (gs_mode.eq.2) then\n'
            '      call gs_qr_h(gs_k,gs_v,gs_w)\n'
            '      else\n'
            '      gs_w=matmul(gs_hb(:,:,gs_mode,gs_k),gs_v)\n'
            '      endif\n')
    if qr_mode in ('qr-all','qr-all-pc'):
        f=replace_one(f,'      gs_y(:,gs_e,gs_j)=matmul(gs_mb(:,:,gs_k),\n     $ gs_x(:,gs_e,gs_j))\n',
            '      call gs_qr_m(gs_k,gs_x(:,gs_e,gs_j),\n'
            '     $ gs_y(:,gs_e,gs_j))\n')
        f=replace_one(f,'      gs_w=matmul(gs_db(:,:,gs_mode,gs_k),gs_v)\n',
            '      if (gs_mode.eq.2) then\n'
            '      call gs_qr_d(gs_k,gs_v,gs_w)\n'
            '      else\n'
            '      gs_w=matmul(gs_db(:,:,gs_mode,gs_k),gs_v)\n'
            '      endif\n')
        f=replace_one(f,'      gs_w=matmul(transpose(gs_db(:,:,gs_mode,gs_k)),\n     $ gs_p(:,gs_e))\n',
            '      if (gs_mode.eq.2) then\n'
            '      call gs_qr_g(gs_k,gs_p(:,gs_e),gs_w)\n'
            '      else\n'
            '      gs_w=matmul(transpose(gs_db(:,:,gs_mode,gs_k)),\n'
            '     $ gs_p(:,gs_e))\n'
            '      endif\n')
    # FGMRES must return a verified iterate if verification itself fails.
    ia=f.index('      subroutine gs_fgmres('); ib=f.index('      subroutine gs_dump(',ia)
    gm=f[ia:ib]
    gm=replace_one(gm,'      real gs_r(25,lelv),gs_w(25,lelv),gs_bp(25,lelv)\n',
        '      real gs_r(25,lelv),gs_w(25,lelv),gs_bp(25,lelv)\n'
        '      real gs_trial(25,lelv)\n')
    gm=replace_one(gm,'      save gs_v,gs_z,gs_r,gs_w,gs_bp\n',
        '      save gs_v,gs_z,gs_r,gs_w,gs_bp,gs_trial\n')
    gm=replace_one(gm,'      if (gs_pcok.ne.1) return\n',
        '      if (gs_pcok.ne.1) then\n'
        '      call gs_outer_abort(gs_phase,gs_it,1,gs_res)\n'
        '      return\n      endif\n')
    gm=replace_one(gm,'     $ gs_inner,gs_innerres,gs_phase,0)\n      if (gs_inner.ne.1) return\n',
        '     $ gs_inner,gs_innerres,gs_phase,0)\n'
        '      if (gs_inner.ne.1) then\n'
        '      call gs_outer_abort(gs_phase,gs_it,2,gs_innerres)\n'
        '      return\n      endif\n')
    gm=replace_one(gm,'      if (gs_l.eq.0) return\n',
        '      if (gs_l.eq.0) then\n'
        '      call gs_outer_abort(gs_phase,gs_it,3,gs_res)\n'
        '      return\n      endif\n')
    gm=replace_one(gm,'      do gs_i=1,gs_l\n      gs_x(:,1:nelv)=gs_x(:,1:nelv)+\n'
        '     $ gs_y(gs_i)*gs_z(:,1:nelv,gs_i)\n      enddo\n'
        '      call gs_project(gs_x,gs_gauge)\n'
        '      call gs_schur(gs_x,gs_w,gs_gauge,gs_inner,\n'
        '     $ gs_innerres,gs_phase,1)\n      if (gs_inner.ne.1) return\n',
        '      gs_trial(:,1:nelv)=gs_x(:,1:nelv)\n'
        '      do gs_i=1,gs_l\n'
        '      gs_trial(:,1:nelv)=gs_trial(:,1:nelv)+\n'
        '     $ gs_y(gs_i)*gs_z(:,1:nelv,gs_i)\n'
        '      enddo\n'
        '      call gs_project(gs_trial,gs_gauge)\n'
        '      call gs_schur(gs_trial,gs_w,gs_gauge,gs_inner,\n'
        '     $ gs_innerres,gs_phase,1)\n'
        '      if (gs_inner.ne.1) then\n'
        '      call gs_outer_abort(gs_phase,gs_it,4,gs_innerres)\n'
        '      return\n      endif\n'
        '      gs_x(:,1:nelv)=gs_trial(:,1:nelv)\n')
    f=f[:ia]+gm+f[ib:]
    # For every failed Schur H solve dump patch RHS and returned iterate.
    # Global reductions happen outside nid condition.
    ia=f.index('      subroutine gs_schur(');ib=f.index('      subroutine gs_fgmres(',ia)
    sch=f[ia:ib]
    sch=replace_one(sch,'      integer gs_gauge,gs_ok,gs_it,gs_phase,gs_check\n',
        '      integer gs_gauge,gs_ok,gs_it,gs_phase,gs_check\n'
        '      integer ee,ii\n      character*80 failfn\n')
    sch=replace_one(sch,'      call gs_d(gs_x,gs_q,2,gs_err)\n',
        '      if (gs_ok.ne.1) then\n'
        '      write(failfn,\'("gs_failed_H_",i1,"_r",i5.5,".dat")\')\n'
        '     $ gs_phase,nid\n'
        "      open(976,file=failfn,status='replace')\n"
        '      write(976,*) gs_phase,gs_check,gs_it,gs_eps,gs_res\n'
        '      do ee=1,nelv\n'
        '      if (gs_slot(ee).eq.0) cycle\n'
        '      do ii=1,49\n'
        '      write(976,*) lglel(ee),ii,gs_gv(ii,ee,:),\n'
        '     $ gs_x(ii,ee,:)\n'
        '      enddo\n      enddo\n      close(976)\n      endif\n'
        '      call gs_d(gs_x,gs_q,2,gs_err)\n')
    f=f[:ia]+sch+f[ib:]
    f+=QR_FORTRAN.replace('@QR_MODE@',str(QR_MODES.index(qr_mode)))
    if any(len(l)>72 for l in f.splitlines() if l[:1].lower() not in ('c','*','!')):
        raise ValueError('fixed form overflow in QR version')
    return f

def prepare(args):
    global qr_mode,qr_pc_floor
    qr_mode=args.arithmetic; qr_pc_floor=args.qr_pc_floor
    # Base prepare verifies all immutable inputs and produces a new directory.
    r2_prepare(args)
    out=args.out.resolve();src=args.source.resolve()
    sl=out/'set.slurm'
    sl.write_text(replace_one(sl.read_text().replace(
        'GSR: pressure recovery, zero CFD steps',
        'GSQ: stable QR recovery, zero CFD steps'),
        'test -s set.re2 && test -s set.ma2\n',
        'test -s set.re2 && test -s set.ma2\n'
        'test -s GS_QR_READY || fail "QR prepare incomplete"\n'))
    report=qr_export(src,out,qr_mode,qr_pc_floor)
    cfgpath=out/'GS_RECOVERY_CONFIG.json'
    cfg=json.loads(cfgpath.read_text())
    cfg.update(stage='2C-7D',arithmetic=qr_mode,qr_pc_floor=qr_pc_floor,
               scope='same weak forms / original DOFs; optional QR factor evaluation and PC rebuild; zero CFD steps')
    cfgpath.write_text(json.dumps(cfg,indent=2))
    manifest=out/'GS_INPUT_SHA256.txt'
    names={line.split(maxsplit=1)[1].strip().lstrip('*') for line in manifest.read_text().splitlines() if line.strip()}
    (out/'GS_QR_READY').write_text('Stage 2C-7D prepared\n')
    names|={'GS_QR_FACTORS.dat','gs_qr_precheck.json','GS_QR_READY'}
    if (out/'gs_pressure_patch_precheck_prior.json').exists():
        names.add('gs_pressure_patch_precheck_prior.json')
    manifest.write_text(''.join(f'{sha(out/n)}  {n}\n' for n in sorted(names)))
    subprocess.run(['bash','-n',str(out/'set.slurm')],check=True)
    print(json.dumps(report,indent=2))
    print('QR READY',out)

def qr_analyze(out):
    cfg=json.loads((out/'GS_RECOVERY_CONFIG.json').read_text())
    report=json.loads((out/'gs_recovery_audit.json').read_text())
    pre=json.loads((out/'gs_qr_precheck.json').read_text())
    loaded=out/'gs_qr_loaded.dat'
    vals=np.loadtxt(loaded,ndmin=1) if loaded.is_file() else np.array([])
    load_ok=bool(vals.shape==(2,) and vals[0]==8 and vals[1]==QR_MODES.index(cfg['arithmetic']))
    abort=out/'gs_outer_abort.dat'
    abort_rows=np.loadtxt(abort,ndmin=2).tolist() if abort.is_file() and abort.stat().st_size else []
    action=out/'gs_qr_action.dat'
    av=np.loadtxt(action,ndmin=1) if action.is_file() else np.array([])
    action_ok=bool(av.shape==(5,) and av[0]==8 and np.isfinite(av).all()
                   and np.max(av[1:])<=1e-9)
    report['qr_action']=av.tolist()
    report['qr_checks']=dict(factors_loaded=load_ok, action_identity=action_ok,
        no_outer_abort=not abort_rows,
        factor_reconstruction=all(max(x['relative_block_errors'].values())<=1e-10 for x in pre['elements'].values()))
    report['outer_abort_rows']=abort_rows
    report['qr_precheck']=pre
    report['diagnostic_pass']=bool(report['diagnostic_pass'] and all(report['qr_checks'].values()))
    report['ready_for_time_stepping']=False
    (out/'gs_qr_audit.json').write_text(json.dumps(report,indent=2))
    (out/'gs_recovery_audit.json').write_text(json.dumps(report,indent=2))
    (out/'gs_audit.json').write_text(json.dumps(report,indent=2))
    return report['diagnostic_pass']


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=('prepare','export','qr-precheck','analyze','collect'))
    ap.add_argument('--source',type=Path,default=Path('ENRICHED_GLOBAL_SOLVER'))
    ap.add_argument('--out',type=Path,default=Path('ENRICHED_PRESSURE_QR_D72'))
    ap.add_argument('--pc',choices=tuple(PC_IDS),default='hybrid')
    ap.add_argument('--arithmetic',choices=QR_MODES,default='qr-all')
    ap.add_argument('--qr-pc-floor',type=float,default=1e-12)
    ap.add_argument('--restart',type=int,default=60)
    ap.add_argument('--pressure-floor',type=float,default=1e-12)
    ap.add_argument('--hmax',type=int,default=400)
    ap.add_argument('--pmax',type=int,default=1000)
    ap.add_argument('--htol',type=float,default=1e-11)
    ap.add_argument('--verify-htol',type=float,default=1e-12)
    ap.add_argument('--ptol',type=float,default=1e-10)
    args=ap.parse_args()
    if not (0<args.qr_pc_floor<1 and 0<args.pressure_floor<1 and args.hmax>0 and args.pmax>0
            and 10<=args.restart<=120 and args.restart<=args.pmax
            and 0<args.verify_htol<=args.htol<1 and 0<args.ptol<1):
        ap.error('invalid controls; require verify_htol<=htol and restart<=pmax')
    if args.command=='qr-precheck':
        if args.out.exists():raise FileExistsError(args.out)
        args.out.mkdir()
        pressure_patch_factor(args.source,args.out,args.pressure_floor)
        print(json.dumps(qr_export(args.source,args.out,args.arithmetic,args.qr_pc_floor),indent=2))
    elif args.command=='export':
        if args.out.exists():raise FileExistsError(args.out)
        print(json.dumps(pressure_patch_factor(args.source,args.out,args.pressure_floor),indent=2))
    elif args.command=='analyze':
        status=0
        try:recovery_analyze(args)
        except SystemExit as e:
            if e.code!=2:raise
            status=2
        if not qr_analyze(args.out):status=2
        print(json.dumps(accuracy_report(args.out),indent=2))
        if status:raise SystemExit(status)
    else:globals()[args.command](args)

if __name__=='__main__':
    main()
