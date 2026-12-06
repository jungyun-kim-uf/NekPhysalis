#!/usr/bin/env python3
"""Stage 2C-7C: constrained global H inverse + pressure Schur diagnostic.

Run from Stage 1 directory. Reuses successful ENRICHED_GLOBAL_OPERATOR
input blocks and snapshot; never modifies the source case or core.
This is a zero-timestep manufactured algebraic solve, not CFD.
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

def checksums(src,require_all=True):
    checks={}
    for line in (src/'GO_INPUT_SHA256.txt').read_text().splitlines():
        digest,name=line.split(maxsplit=1);name=name.strip().lstrip('*')
        if Path(name).name!=name:raise ValueError('unsafe hash entry')
        p=src/name
        if not p.is_file() and not require_all:continue
        if not p.is_file() or sha(p)!=digest:raise ValueError(f'GO input hash mismatch: {name}')
        checks[name]=digest
    for eid in IDS:
        if f'GO_{eid:06d}.dat' not in checks:raise ValueError('missing block hash')
    return checks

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

def pcg_patch(H,F,b,tol=1e-9,maxit=400):
    x=np.zeros_like(b);r=b.copy();z=F@(F.T@r);p=z.copy()
    rz=r@z;norm=np.linalg.norm(b);it=0
    for it in range(1,maxit+1):
        a=H@p;den=p@a
        if not np.isfinite(den) or den<=0 or rz<=0:break
        alpha=rz/den;x+=alpha*p;r-=alpha*a
        if it%50==0 or np.linalg.norm(r)<=tol*norm:
            r=b-H@x
            if np.linalg.norm(r)<=tol*norm:break
            z=F@(F.T@r);p=z.copy();rz=r@z;continue
        z=F@(F.T@r);rz2=r@z;p=z+(rz2/rz)*p;rz=rz2
    return it,float(np.linalg.norm(b-H@x)/norm),x

def export_blocks(src,out,args):
    checksums(src,False)
    meta=json.loads((src/'global_expected.json').read_text())
    if sorted(map(int,meta['elements']))!=list(IDS):raise ValueError('unexpected patch')
    nodes=sorted({tuple(np.round(x,9)) for e in meta['elements'].values() for x in e['nodes']})
    if len(nodes)!=325:raise ValueError('expected 325 patch nodes')
    index={x:i for i,x in enumerate(nodes)}
    H=np.zeros((650,650));M=np.zeros_like(H);mapping={}
    for eid in IDS:
        xy,_,b=read_block(src,eid)
        if np.max(abs(xy-np.asarray(meta['elements'][str(eid)]['nodes'])))>1e-12:raise ValueError('block geometry mismatch')
        m,k,kr,d=b[1]
        ii=np.array([index[tuple(np.round(x,9))] for x in xy])
        for off,kk in ((0,k),(325,kr)):
            jj=ii+off
            H[np.ix_(jj,jj)]+=75000*m+1e-4*kk
            M[np.ix_(jj,jj)]+=m
    for key,xy in meta['expected_copies'].items():
        eid,i=map(int,key.split(':'))
        if not 1<=i<=49:raise ValueError('invalid copy index')
        row=mapping.setdefault(eid,np.zeros(49,dtype=int))
        row[i-1]=index[tuple(np.round(xy,9))]+1
    if sum(np.count_nonzero(v) for v in mapping.values())!=450:raise ValueError('unexpected copy count')
    for eid in IDS:
        if np.count_nonzero(mapping[eid])!=49:raise ValueError('incomplete patch map')
    active=np.r_[np.ones(325,bool),np.asarray(nodes)[:,1]>1e-10]
    Hf=H[np.ix_(active,active)]
    Mf=M[np.ix_(active,active)]
    asym=np.max(abs(Hf-Hf.T))/np.max(abs(Hf))
    if asym>1e-12 or min(np.diag(Hf))<=0:raise ValueError('invalid patch Gram block')
    Hf=(Hf+Hf.T)*.5
    scale=np.sqrt(np.diag(Hf))
    Hs=Hf/scale[:,None]/scale[None,:]
    eig,Q=eigh(Hs)
    floor=args.pc_floor*eig[-1]
    if eig[0]<-1e-12*eig[-1]:raise ValueError('patch negative mode exceeds roundoff')
    # Floor ONLY the preconditioner; actual H and D are unchanged.
    F=(Q/np.sqrt(np.maximum(eig,floor))[None,:])/scale[:,None]
    factor=np.zeros((650,650));factor[active,:len(eig)]=F
    out.mkdir(parents=True,exist_ok=True)
    with (out/'GS_PATCH.dat').open('w') as f:
        f.write('325\n');np.savetxt(f,nodes,fmt='%.17e')
        np.savetxt(f,factor.T,fmt='%.17e')
    with (out/'GS_MAP.dat').open('w') as f:
        f.write(f'{len(mapping)}\n')
        for eid,row in sorted(mapping.items()):f.write(str(eid)+' '+' '.join(map(str,row))+'\n')
    (out/'GS_CONFIG.dat').write_text(f'{args.hmax} {args.pmax} {args.htol:.17e} {args.ptol:.17e}\n')
    # Actual patch-only (not global MPI) preconditioner diagnostic.
    x0=np.r_[.03*np.cos(np.asarray(nodes)[:,0]),.01*np.asarray(nodes)[:,1]][active]
    it,res,x=pcg_patch(Hf,F,Hf@x0,args.htol,args.hmax)
    err=x-x0
    en=float(np.sqrt(max(0.,err@Hf@err)/(x0@Hf@x0)))
    mass=float(np.sqrt(max(0.,err@Mf@err)/(x0@Mf@x0)))
    report=dict(scope='assembled enriched patch only; no exterior contribution to patch PC; actual full H is not altered',
        nodes=325,copies=450,patch_elements=list(IDS),active_patch_dofs=int(active.sum()),
        discarded_operator_dofs=0,pc_floor_relative=args.pc_floor,pc_floor_absolute=float(floor),
        preconditioner_floored_modes=int(np.sum(eig<floor)),scaled_eigen_min=float(eig[0]),
        scaled_eigen_max=float(eig[-1]),scaled_condition=float(eig[-1]/max(eig[0],np.finfo(float).tiny)),
        patch_diag_min=float(np.min(np.diag(Hf))),patch_diag_max=float(np.max(np.diag(Hf))),
        relative_asymmetry=float(asym),patch_pcg_iterations=it,patch_pcg_true_relative_residual=res,
        patch_pcg_relative_coefficient_error=float(np.linalg.norm(x-x0)/np.linalg.norm(x0)),
        patch_pcg_relative_energy_error=en,patch_pcg_relative_velocity_L2_error=mass,
        hmax=args.hmax,pmax=args.pmax,htol=args.htol,ptol=args.ptol)
    (out/'gs_patch_precheck.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    return report


def export_boundary(src,out):
    """Independent physical outer-face quadrature, for the verified affine box only."""
    b=(src/'audit_snapshot.fld').read_bytes()
    h=b[:132].decode('ascii').split()
    if h[0]!='#std' or h[11]!='XUP' or int(h[9])!=0 or int(h[10])!=1:
        raise ValueError('requires single XUP snapshot')
    word,nx,ny,nz,nel,nelgt=map(int,h[1:7])
    if (nx,ny,nz,nel,nelgt)!=(7,7,1,6400,6400) or word not in (4,8):raise ValueError('unexpected snapshot size')
    if int(h[8])!=40000 or abs(float(h[7])-.8)>1e-9:raise ValueError('unexpected snapshot step/time')
    endian=next((e for e in ('<','>') if abs(np.frombuffer(b[132:136],dtype=e+'f4')[0]-6.54321)<1e-4),None)
    if endian is None:raise ValueError('bad endian marker')
    ids=np.frombuffer(b,dtype=endian+'i4',count=nel,offset=136)
    if not np.array_equal(np.sort(ids),np.arange(1,nel+1)):raise ValueError('bad element IDs')
    raw=np.frombuffer(b,dtype=endian+'f'+str(word),count=nel*98,offset=136+4*nel).reshape(nel,2,49)/A
    lo=raw.min(axis=2);hi=raw.max(axis=2)
    if np.max(abs(hi-lo-1))>1e-8:raise ValueError('not affine unit box elements')
    gl=lo.min(axis=0);gh=hi.max(axis=0);dims=np.rint(gh-gl).astype(int)
    ij=np.rint(lo-gl).astype(int)
    if abs(gl[1])>1e-8 or np.max(abs(ij-(lo-gl)))>1e-8 or np.prod(dims)!=nel or len(set(map(tuple,ij)))!=nel:
        raise ValueError('not complete uniform rectangular domain')
    xax,_,_=read_block(src,71);xoff,_,_=read_block(src,231)
    xref=2*(xax[:7,0]-xax[:,0].min())-1
    yaxis=2*(xax[::7,1]-xax[:,1].min())-1
    yoff=2*(xoff[::7,1]-xoff[:,1].min())-1
    q,w=leggauss(12);t=(q+1)/2
    bx=legvander(q,6)@np.linalg.inv(legvander(xref,6))
    wa=(w/2)@bx
    rows=[];totals=[0.,0.,0.]
    for e,l,u,cell in zip(ids,lo,hi,ij):
        if cell[0]==0 or cell[0]==dims[0]-1:
            yref=yaxis if cell[1]==0 else yoff
            by=legvander(q,6)@np.linalg.inv(legvander(yref,6))
            wy=((w/2)*(l[1]+t))@by*A*A
            for side,ii,sgn,idx in [(0,0,-1,0),(dims[0]-1,6,1,1)]:
                if cell[0]==side:
                    for j,v in enumerate(wy):rows.append((int(e),7*j+ii+1,1,sgn*float(v)))
                    totals[idx]+=float(np.sum(wy))
        if cell[1]==dims[1]-1:
            wr=wa*u[1]*A*A
            for j,v in enumerate(wr):rows.append((int(e),43+j,2,float(v)))
            totals[2]+=float(np.sum(wr))
    expected=[.5*(gh[1]*A)**2,.5*(gh[1]*A)**2,(gh[1]*A)*(gh[0]-gl[0])*A]
    if np.max(abs(np.asarray(totals)-expected))>1e-10*max(expected):raise ValueError('boundary quadrature area error')
    with (out/'GS_BOUNDARY.dat').open('w') as f:
        f.write(f'{len(rows)}\n')
        for e,i,c,w in rows:f.write(f'{e} {i} {c} {w:.17e}\n')
    report=dict(bounds_nondimensional=[gl.tolist(),gh.tolist()],dimensions=dims.tolist(),face_node_entries=len(rows),
                face_areas_per_radian=totals,expected_face_areas_per_radian=expected,
                scope='Independent outer-face polynomial integration; physical units per radian')
    (out/'gs_boundary_precheck.json').write_text(json.dumps(report,indent=2))
    return report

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

def prepare(args):
    src=args.source.resolve();out=args.out.resolve()
    if out.exists():raise FileExistsError(f'{out}: use a fresh --out directory')
    checks=checksums(src)
    audit=json.loads((src/'global_audit.json').read_text())
    if not audit.get('action_pass') or not audit.get('normalization_pass'):
        raise ValueError('previous global action or normalization did not pass')
    # Raw radial identity failure is explicitly retested using actual masks.
    for name in ('set.usr','set.par','set.slurm','SIZE','set.re2','set.ma2','makenek','audit_snapshot.fld',
                 'README_Q6_Diagnostic.md','ACTIVE_CORE_BK/core/navier1.f','ACTIVE_CORE_BK/core/induct.f'):
        if not (src/name).is_file():raise FileNotFoundError(src/name)
    usr=(src/'set.usr').read_text()
    anchor='      subroutine userchk\n'
    if usr.count(anchor)!=1:raise ValueError('expected exactly one GO userchk')
    idx=usr.index(anchor)
    if 'GO_COMPLETE' not in usr[idx:] or 'go_ids /71,72,73,74,231,232,233,234/' not in usr[idx:]:
        raise ValueError('unexpected previous userchk')
    if re.search(r'(?im)^\s*(?:subroutine|(?:real|integer)\s+function)\s+\w+',usr[idx+len(anchor):]):
        raise ValueError('unexpected routines after GO userchk; refuse to remove')
    if re.search(r'(?im)^\s*subroutine\s+gs_',usr[:idx]):raise ValueError('GS routine collision')
    par=(src/'set.par').read_text()
    if not re.search(r'(?im)^\s*numSteps\s*=\s*0\s*$',par):raise ValueError('requires zero-step diagnostic')
    if not re.search(r'(?im)^\s*startFrom\s*=\s*audit_snapshot\.fld\s*$',par):raise ValueError('unexpected snapshot')
    size=(src/'SIZE').read_text()
    if not re.search(r'(?i)parameter\s*\(\s*lpmin\s*=\s*8\s*\)',size):raise ValueError('SIZE lpmin must be 8')
    if not re.search(r'(?i)lelt\s*=\s*lelg/lpmin\s*\+\s*8',size):raise ValueError('verify SIZE capacity')
    cpath=args.n13/'stage35AD_coeff8.dat'
    coeff=np.loadtxt(cpath,ndmin=2);coeff=coeff[coeff[:,0]==40000]
    if len(coeff)!=3 or not np.array_equal(np.sort(coeff[:,2]),[1,2,3]) or not np.isfinite(coeff).all():
        raise ValueError('missing/invalid HN3 final coefficients')
    coeff=coeff[np.argsort(coeff[:,2]),5:7]
    sl=(src/'set.slurm').read_text()
    sl=re.sub(r'(?m)^#SBATCH\s+--(?:partition|account|qos)(?:=|\s+).*\n','',sl)
    sl=sl.replace('#SBATCH --nodes=1','#SBATCH --account=ccmt\n#SBATCH --qos=ccmt\n#SBATCH --nodes=1',1)
    sl=sl.replace('GO_INPUT_SHA256.txt','GS_INPUT_SHA256.txt').replace('GO_COMPLETE','GS_COMPLETE')
    sl=sl.replace('GO: global operator audit, zero CFD steps','GS: constrained global inverse audit, zero CFD steps')
    for key in ('#SBATCH --account=ccmt','#SBATCH --qos=ccmt','#SBATCH --ntasks=8','#SBATCH --ntasks-per-node=8'):
        if sl.count(key)!=1:raise ValueError(f'Slurm anchor mismatch: {key}')
    if '--partition=ccmt' in sl or re.search(r'(?:-n|-np|--ntasks=|--ntasks-per-node=)\s*16\b',sl):raise ValueError('stale allocation')
    if 'GS_INPUT_SHA256.txt' not in sl or 'GS_COMPLETE' not in sl:raise ValueError('Slurm hash/completion anchors')
    # New directory only. Never copy old executable, results or private build.
    out.mkdir()
    for p in src.iterdir():
        if p.is_file() and (p.name in {'SIZE','STAGE12','makenek','makefile','audit_snapshot.fld','global_expected.json','global_audit.json','GO_INPUT_SHA256.txt','source_hashes.json'} or
           p.name.startswith('GO_') and p.suffix=='.dat' or
           p.suffix in {'.sh','.py','.box','.re2','.ma2','.map','.rea','.usr','.par','.slurm','.h','.inc','.md','.cfg','.txt'}):
            shutil.copy2(p,out/p.name)
    shutil.copytree(src/'ACTIVE_CORE_BK/core',out/'ACTIVE_CORE_BK/core')
    (out/'set.usr').write_text(usr[:idx]+FORTRAN)
    (out/'set.slurm').write_text(sl)
    np.savetxt(out/'GS_LAMB_COEFF.dat',coeff,fmt='%.17e')
    export_blocks(src,out,args)
    export_boundary(src,out)
    source_manifest=dict(source=str(src),input_hashes=checks,n13_coefficient_file=str(cpath),n13_coeff_sha256=sha(cpath),
        original_core_hashes={str(p.relative_to(src)):sha(p) for p in (src/'ACTIVE_CORE_BK/core').rglob('*') if p.is_file()})
    (out/'gs_provenance.json').write_text(json.dumps(source_manifest,indent=2))
    files=[out/n for n in ('set.usr','set.par','set.slurm','SIZE','audit_snapshot.fld','set.re2','set.ma2',
        'GS_PATCH.dat','GS_MAP.dat','GS_CONFIG.dat','GS_LAMB_COEFF.dat','GS_BOUNDARY.dat','global_expected.json')]
    files+=sorted(out.glob('GO_*.dat'))
    files+=sorted(p for p in (out/'ACTIVE_CORE_BK/core').rglob('*') if p.is_file())
    (out/'GS_INPUT_SHA256.txt').write_text(''.join(f'{sha(p)}  {p.relative_to(out)}\n' for p in files))
    subprocess.run(['bash','-n',str(out/'set.slurm')],check=True)
    print('READY',out)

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

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=('prepare','export','analyze','collect'))
    ap.add_argument('--source',type=Path,default=Path('ENRICHED_GLOBAL_OPERATOR'))
    ap.add_argument('--out',type=Path,default=Path('ENRICHED_GLOBAL_SOLVER'))
    ap.add_argument('--n13',type=Path,default=Path('NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P'))
    ap.add_argument('--pc-floor',type=float,default=1e-12)
    ap.add_argument('--hmax',type=int,default=400)
    ap.add_argument('--pmax',type=int,default=200)
    ap.add_argument('--htol',type=float,default=1e-9)
    ap.add_argument('--ptol',type=float,default=1e-7)
    args=ap.parse_args()
    if not (0<args.pc_floor<1 and args.hmax>0 and args.pmax>0 and 0<args.htol<1 and 0<args.ptol<1):ap.error('invalid tolerances or iteration limits')
    if args.command=='export':
        if args.out.exists():raise FileExistsError(args.out)
        export_blocks(args.source,args.out,args)
    else:globals()[args.command](args)

if __name__=='__main__':main()
