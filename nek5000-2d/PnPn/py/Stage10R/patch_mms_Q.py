#!/usr/bin/env python3
"""Exact-field diagnostic hooks. Do not use in Re100 production."""

from pathlib import Path
import NekPhysalis_stage9P_all_orders as sp
import Stage9Z as sz
from manufactured_Q import COEFF
HERE=Path(__file__).resolve().parent
def change(usr,name,fn):
    a,b,s=sp.get_sub(usr,name)
    return usr[:a]+fn(s)+usr[b:]
def patch_mms(usr,exact_inside):
    def ic(s):
        s=sz.once(s,"      integer s21_mode\n","      integer s21_mode\n      real qm_p,qm_fx,qm_fy\n")
        s=sz.once(s,"      call zp_validation_config\n","""      call qm_eval(x,y,ux,uy,qm_p,qm_fx,qm_fy)
      uz=0.d0
      return
      call zp_validation_config
""")
        return s
    def userf(s):
        s=sz.once(s,"      real a,rho_f,nu,mu,pgrad,pstar\n","      real a,rho_f,nu,mu,pgrad,pstar\n      real qm_u,qm_v,qm_p\n")
        s=sz.once(s,"      e=gllel(eg)\n","""      call qm_eval(x,y,qm_u,qm_v,qm_p,ffx,ffy)
      ffz=0.d0
      return
      e=gllel(eg)
""")
        return s
    usr=change(usr,"useric",ic)
    usr=change(usr,"userf",userf)
    def init(s):
        return """      subroutine stage21_initialize_stokes_pressure
      include 'SIZE'
      include 'TOTAL'
      integer e,i,j,k,il,ntot2
      real qm_u,qm_v,qm_fx,qm_fy
      do e=1,nelv
      do k=1,lz2
      do j=1,ly2
      do i=1,lx2
         call qm_eval(xm2(i,j,k,e),ym2(i,j,k,e),
     $       qm_u,qm_v,pr(i,j,k,e),qm_fx,qm_fy)
      enddo
      enddo
      enddo
      enddo
      ntot2=lx2*ly2*lz2*nelv
      do il=1,lorder2
         call copy(prlag(1,1,1,1,il),pr,ntot2)
      enddo
      return
      end

"""
    usr=change(usr,"stage21_initialize_stokes_pressure",init)
    def freeze(s):
        marker="      if (nid.eq.0) then\n         open(newunit=ne_unit,file='ne_coeff_history.dat',"
        code=f"""c     MMS only: actual raw extraction still recorded; prescribed
c     classical coefficient isolates the native transmission path.
      do ne_k=1,5
         s35p8(ne_k)=0.d0
         s35f8(ne_k)=0.d0
      enddo
      s35f8(1)={sp.fnum(COEFF[1])}

"""
        return sz.once(s,marker,code+marker)
    usr=change(usr,"s35ad_axisym8_update",freeze)
    if exact_inside:
        usr=change(usr,"s35bd_direct_exterior_velocity_cage",
             lambda s:sz.once(s,"      call sn_apply_ghost\n","      call sn_apply_ghost\n      call qm_inner_u\n"))
        def press(s):
            marker="\n         call s35ad_axisym8_press(xx,yy,zz,rr,aa,pt)\n"
            s=sz.once(s,marker,marker+"         call qm_pressure(zz,xx,pt)\n")
            marker="            call sn9n_core_pressure(xx,yy,zz,rr,aa,sm_min,pt)\n"
            s=sz.once(s,marker,marker+"            call qm_pressure(zz,xx,pt)\n")
            return s
        usr=change(usr,"sm_lift_begin",press)
        usr+=r"""
      subroutine qm_pressure(xq,yq,pq)
      real xq,yq,pq,uq,vq,fxq,fyq
      call qm_eval(xq,yq,uq,vq,pq,fxq,fyq)
      return
      end

      subroutine qm_inner_u
      include 'SIZE'
      include 'TOTAL'
      integer qi(lx1,ly1,lz1,lelv),qc(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ qi,qc
      real qu(lx1,ly1,lz1,lelv),qv(lx1,ly1,lz1,lelv)
      real qw(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ qu,qv,qw
      integer i,j,k,e
      real qp,qfx,qfy
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         if (qi(i,j,k,e).eq.1) then
            call qm_eval(xm1(i,j,k,e),ym1(i,j,k,e),
     $          qu(i,j,k,e),qv(i,j,k,e),qp,qfx,qfy)
            qw(i,j,k,e)=0.d0
         endif
      enddo
      enddo
      enddo
      enddo
      return
      end
"""
    usr+="\n"+(HERE/"qm_exact.f").read_text()
    return usr
