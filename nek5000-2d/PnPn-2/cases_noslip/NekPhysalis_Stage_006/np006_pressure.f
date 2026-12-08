c     Stage006: regular fictitious pressure only; preserve physical
c     Lamb field and all existing Pin S1 values. Fixed axisymmetric sphere.
      subroutine np006_pcore(np6_z,np6_r,np6_rc,np6_pc,
     $ np6_fc,np6_scale,np6_p)
      implicit none
      integer np6_n
      real np6_z,np6_r,np6_rc,np6_pc(8),np6_fc(8),np6_scale
      real np6_p,np6_s,np6_x,np6_y,np6_dy,np6_nn,np6_b
      real np6_t,np6_alpha,np6_rad,np6_poly
      np6_s=sqrt(np6_z**2+np6_r**2)
      np6_p=0.0
      if (np6_s.le.1.0d-30) return
      np6_x=np6_z/np6_s
      do np6_n=1,3
         np6_nn=float(np6_n)
         call s35ad_y0(np6_n,np6_x,np6_y,np6_dy)
         np6_b=-0.5*np6_nn*(2.0*np6_nn-1.0)
     $      /(np6_nn+1.0)*np6_pc(np6_n)
     $      -np6_nn*(2.0*np6_nn-1.0)*(2.0*np6_nn+1.0)
     $      /(np6_nn+1.0)*np6_fc(np6_n)
         if (np6_s.ge.np6_rc) then
            np6_rad=np6_pc(np6_n)*np6_s**np6_n
     $             +np6_b*np6_s**(-np6_n-1)
         else
c           Second Taylor jet in (s/rc)^2-1; finite at the origin.
            np6_alpha=-np6_nn-0.5
            np6_t=(np6_s/np6_rc)**2-1.0
            np6_poly=1.0+np6_alpha*np6_t
     $        +0.5*np6_alpha*(np6_alpha-1.0)*np6_t**2
            np6_rad=np6_s**np6_n*(np6_pc(np6_n)
     $         +np6_b*np6_rc**(-2*np6_n-1)*np6_poly)
         endif
         np6_p=np6_p+np6_rad*np6_y
      enddo
      np6_p=np6_p*np6_scale
      return
      end

      subroutine np006_pressure_lift(np6_up,np6_dt,
     $ np6_mean,np6_active)
      include 'SIZE'
      include 'TOTAL'
      real np6_up(lx2,ly2,lz2,lelv),np6_dt,np6_mean
      integer np6_active,np6_e,np6_i,np6_j,np6_k,np6_fu
      integer np6_count,np6_ncg
      integer np6_ip(lx2,ly2,lz2,lelv)
      integer np6_cp(lx2,ly2,lz2,lelv)
      common /physalis_masks_p/ np6_ip,np6_cp
      real np6_pbc(lx2,ly2,lz2,lelv)
      common /physalis_bc_p/ np6_pbc
      real np6_lift(lx2,ly2,lz2,lelv)
      integer np6_dirich
      common /phys_cage_phi_bc/ np6_lift,np6_dirich
      real np6_xp,np6_yp,np6_zp,np6_upart,np6_vpart,np6_wpart
      real np6_ox,np6_oy,np6_oz,np6_a,np6_rhop
      common /physalis_particle/ np6_xp,np6_yp,np6_zp,
     $ np6_upart,np6_vpart,np6_wpart,np6_ox,np6_oy,np6_oz,
     $ np6_a,np6_rhop
      real np6_pc(8),np6_fc(8),np6_pr(8),np6_fr(8)
      common /s35ad_lamb8/ np6_pc,np6_fc,np6_pr,np6_fr
      real np6_rc,np6_s,np6_z,np6_r,np6_p,np6_delta
      real np6_scale,np6_pmax,np6_dmax,np6_cerr
      if (ldim.ne.2.or..not.ifaxis.or.lx2.ne.lx1-2)
     $   call exitt
      if (np6_a.le.0.0.or.np6_dt.le.0.0) call exitt
      if (abs(np6_xp)+abs(np6_yp)+abs(np6_upart)
     $  +abs(np6_vpart)+abs(np6_wpart)+abs(np6_ox)
     $  +abs(np6_oy)+abs(np6_oz).gt.1.0d-12) call exitt
      np6_rc=1.0e20
      np6_ncg=0
      do np6_e=1,nelv
      do np6_k=1,lz2
      do np6_j=1,ly2
      do np6_i=1,lx2
         if (np6_cp(np6_i,np6_j,np6_k,np6_e).ne.1) cycle
         if (np6_ip(np6_i,np6_j,np6_k,np6_e).ne.1)
     $      call exitt
         np6_z=(xm2(np6_i,np6_j,np6_k,np6_e)-np6_zp)/np6_a
         np6_r=(ym2(np6_i,np6_j,np6_k,np6_e)-np6_xp)/np6_a
         np6_s=sqrt(np6_z**2+np6_r**2)
         np6_rc=min(np6_rc,np6_s)
         np6_ncg=np6_ncg+1
      enddo
      enddo
      enddo
      enddo
      np6_rc=glmin(np6_rc,1)
      np6_ncg=iglsum(np6_ncg,1)
      if (np6_ncg.le.0.or.np6_rc.le.0.0.or.
     $    np6_rc.gt.1.0) call exitt
      np6_scale=abs(param(2))**2/
     $ (max(abs(param(1)),1.0d-30)*np6_a**2)
      np6_pmax=0.0
      np6_dmax=0.0
      np6_cerr=0.0
      np6_count=0
      do np6_e=1,nelv
      do np6_k=1,lz2
      do np6_j=1,ly2
      do np6_i=1,lx2
         if (np6_ip(np6_i,np6_j,np6_k,np6_e).ne.1) cycle
         np6_z=(xm2(np6_i,np6_j,np6_k,np6_e)-np6_zp)/np6_a
         np6_r=(ym2(np6_i,np6_j,np6_k,np6_e)-np6_xp)/np6_a
         call np006_pcore(np6_z,np6_r,np6_rc,np6_pc,np6_fc,
     $      np6_scale,np6_p)
         if (np6_cp(np6_i,np6_j,np6_k,np6_e).eq.1) then
c           Check exact existing cage pressure (stationary frame).
            np6_cerr=max(np6_cerr,abs(np6_p-
     $         np6_pbc(np6_i,np6_j,np6_k,np6_e)))
            cycle
         endif
c        Same global gauge shift as existing mean-free cage target.
c        This is a prescribed pressure correction in already removed
c        DOFs, not an extra wall condition or velocity overwrite.
         np6_delta=np6_p-np6_mean-
     $      np6_up(np6_i,np6_j,np6_k,np6_e)
         if (np6_active.eq.1)
     $      np6_lift(np6_i,np6_j,np6_k,np6_e)=np6_delta*np6_dt
         np6_count=np6_count+1
         np6_pmax=max(np6_pmax,abs(np6_p))
         np6_dmax=max(np6_dmax,abs(np6_delta))
      enddo
      enddo
      enddo
      enddo
      np6_cerr=glmax(np6_cerr,1)
      np6_pmax=glmax(np6_pmax,1)
      np6_dmax=glmax(np6_dmax,1)
      np6_count=iglsum(np6_count,1)
      if (np6_cerr.gt.1.0d-10*max(1.0,np6_pmax)) then
         if (nid.eq.0) write(6,*) 'NP006 cage mismatch',np6_cerr
         call exitt
      endif
      if (nid.eq.0.and.(istep.le.10.or.mod(istep,25).eq.0
     $    .or.lastep.eq.1)) then
         open(newunit=np6_fu,file='stage006_pressure_lift.dat',
     $      status='unknown',position='append')
         write(np6_fu,'(4i10,1p7e25.16)')
     $      istep,np6_active,np6_ncg,np6_count,time,np6_dt,
     $      np6_mean,np6_rc,np6_pmax,np6_dmax,np6_cerr
         close(np6_fu)
      endif
      return
      end
