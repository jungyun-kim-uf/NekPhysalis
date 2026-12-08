#!/usr/bin/env python3
"""Patch anchor and fixed-form compile check using actual inspected routine.
Minimal stubs only: does not compile or run Nek5000."""
from pathlib import Path
import subprocess,tempfile
from prepare_probes import patch
SOURCE='''      subroutine s35bd_direct_exterior_velocity_cage
c     Keep a safe fallback for non-Uin Stage35BA modes.  This package
c     actually runs mode 22 only.
      include 'SIZE'
      include 'TOTAL'

      integer mask_inside_u(lx1,ly1,lz1,lelv)
      integer mask_cage_u(lx1,ly1,lz1,lelv)
      real u_bc_cage(lx1,ly1,lz1,lelv)
      real v_bc_cage(lx1,ly1,lz1,lelv)
      real w_bc_cage(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mask_inside_u,mask_cage_u
      common /physalis_bc_u/ u_bc_cage,v_bc_cage,w_bc_cage

      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop

      integer sp_cons_mode
      common /sp_cons_i/ sp_cons_mode
      integer e,i,j,k
      real bd_rx,bd_ry,bd_rz,bd_rr
      real bd_ux,bd_uy,bd_uz,bd_rho,bd_nu,bd_cut

      bd_rho=max(abs(param(1)),1.0e-30)
      bd_nu=abs(param(2))/bd_rho
      bd_cut=1.0e-10*max(phys_a,1.0e-30)

      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         if (mask_cage_u(i,j,k,e).ne.1) cycle
         if (ldim.eq.2) then
            bd_rx=ym1(i,j,k,e)-phys_xp
            bd_ry=0.0-phys_yp
            bd_rz=xm1(i,j,k,e)-phys_zp
         else
            bd_rx=xm1(i,j,k,e)-phys_xp
            bd_ry=ym1(i,j,k,e)-phys_yp
            bd_rz=zm1(i,j,k,e)-phys_zp
         endif
         bd_rr=sqrt(bd_rx*bd_rx+bd_ry*bd_ry+bd_rz*bd_rz)
         call s35ad_axisym8_vel(bd_rx,bd_ry,bd_rz,bd_rr,
     $      phys_a,bd_nu,bd_ux,bd_uy,bd_uz)
         u_bc_cage(i,j,k,e)=
     $      phys_wp+phys_ox*bd_ry-phys_oy*bd_rx+bd_uz
         v_bc_cage(i,j,k,e)=
     $      phys_up+phys_oy*bd_rz-phys_oz*bd_ry+bd_ux
         if (sp_cons_mode.eq.2) then
            w_bc_cage(i,j,k,e)=
     $         phys_vp+phys_oz*bd_rx-phys_ox*bd_rz+bd_uy
         else
            w_bc_cage(i,j,k,e)=0.0
         endif
         if (abs(ym1(i,j,k,e)).le.bd_cut)
     $      v_bc_cage(i,j,k,e)=0.0
      enddo
      enddo
      enddo
      enddo

      call physalis_update_velocity_cage_residual
      return
      end
'''
with tempfile.TemporaryDirectory() as d:
    d=Path(d);s=patch(SOURCE,Path('np002_interior.f').read_text());(d/'patch.f').write_text(s)
    (d/'SIZE').write_text('      integer lx1,ly1,lz1,lelv,ldim\n      parameter(lx1=3,ly1=3,lz1=1,lelv=2,ldim=2)\n')
    (d/'TOTAL').write_text('      integer nelv\n      real param(2),xm1(lx1,ly1,lz1,lelv)\n      real ym1(lx1,ly1,lz1,lelv),zm1(lx1,ly1,lz1,lelv)\n      common /stub/ param,xm1,ym1,zm1,nelv\n')
    subprocess.run(['gfortran','-c','-fdefault-real-8','-fdefault-double-8','-std=legacy','-I'+str(d),str(d/'patch.f'),'-o',str(d/'patch.o')],check=True)
print('Exact inspected active-routine excerpt: patch anchor + standalone fixed-form compile PASS (stub includes; no Nek link)')
