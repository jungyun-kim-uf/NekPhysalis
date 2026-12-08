c     Stage006: actual native momentum/cage data; read only.
      subroutine np006_snapshot(np6_phase,np6_rhsz,np6_rhsr,
     $ np6_huz,np6_hur,np6_h1,np6_h2)
      include 'SIZE'
      include 'TOTAL'
      integer np6_phase,np6_e,np6_i,np6_j,np6_f1,np6_f2
      integer np6_im(lx1,ly1,lz1,lelv)
      integer np6_cm(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ np6_im,np6_cm
      real np6_uc(lx1,ly1,lz1,lelv)
      real np6_vc(lx1,ly1,lz1,lelv)
      real np6_wc(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ np6_uc,np6_vc,np6_wc
      integer np6_ip(lx2,ly2,lz2,lelv)
      integer np6_cp(lx2,ly2,lz2,lelv)
      common /physalis_masks_p/ np6_ip,np6_cp
      real np6_pb(lx2,ly2,lz2,lelv)
      common /physalis_bc_p/ np6_pb
      real np6_phi(lx2,ly2,lz2,lelv)
      integer np6_dir
      common /phys_cage_phi_bc/ np6_phi,np6_dir
      real np6_pc(8),np6_fc(8),np6_pr(8),np6_fr(8)
      common /s35ad_lamb8/ np6_pc,np6_fc,np6_pr,np6_fr
      real np6_rhsz(lx1,ly1,lz1,lelv)
      real np6_rhsr(lx1,ly1,lz1,lelv)
      real np6_huz(lx1,ly1,lz1,lelv)
      real np6_hur(lx1,ly1,lz1,lelv)
      real np6_h1(lx1,ly1,lz1,lelv),np6_h2(lx1,ly1,lz1,lelv)
      real np6_terms(8),np6_pl
      character*80 np6_name1,np6_name2
      logical np6_open
      if (istep.le.0) return
      if (.not.(istep.le.2.or.istep.eq.10.or.istep.eq.25.or.
     $    mod(istep,250).eq.0.or.lastep.eq.1)) return
      if (ldim.ne.2) call exitt
      if (nid.eq.0.and.np6_phase.eq.0) then
         open(newunit=np6_f1,file='stage006_coeff_used.dat',
     $      status='unknown',position='append')
         write(np6_f1,'(i10,1p7e25.16)') istep,time,
     $      (np6_pc(np6_i),np6_fc(np6_i),np6_i=1,3)
         close(np6_f1)
      endif
      np6_open=.false.
      do np6_e=1,nelv
c        All velocity cut elements, including both ownership sides.
         if (minval(np6_im(:,:,:,np6_e)).ne.0.or.
     $       maxval(np6_im(:,:,:,np6_e)).ne.1) cycle
         if (.not.np6_open) then
            write(np6_name1,'(a,i8.8,a)')
     $         'stage006_m1_rank',nid,'.dat'
            write(np6_name2,'(a,i8.8,a)')
     $         'stage006_m2_rank',nid,'.dat'
            open(newunit=np6_f1,file=np6_name1,
     $           status='unknown',position='append')
            open(newunit=np6_f2,file=np6_name2,
     $           status='unknown',position='append')
            np6_open=.true.
         endif
         do np6_j=1,ly1
         do np6_i=1,lx1
            np6_terms=0.0
            if (np6_phase.eq.0) then
               np6_terms(1)=np6_h1(np6_i,np6_j,1,np6_e)
               np6_terms(2)=np6_h2(np6_i,np6_j,1,np6_e)
               np6_terms(3)=bfx(np6_i,np6_j,1,np6_e)
               np6_terms(4)=bfy(np6_i,np6_j,1,np6_e)
               np6_terms(5)=np6_rhsz(np6_i,np6_j,1,np6_e)
               np6_terms(6)=np6_rhsr(np6_i,np6_j,1,np6_e)
               np6_terms(7)=np6_huz(np6_i,np6_j,1,np6_e)
               np6_terms(8)=np6_hur(np6_i,np6_j,1,np6_e)
            endif
            write(np6_f1,'(7i10,1p18e25.16)')
     $       istep,np6_phase,lglel(np6_e),np6_i,np6_j,
     $       np6_im(np6_i,np6_j,1,np6_e),
     $       np6_cm(np6_i,np6_j,1,np6_e),time,
     $       xm1(np6_i,np6_j,1,np6_e),ym1(np6_i,np6_j,1,np6_e),
     $       vx(np6_i,np6_j,1,np6_e),vy(np6_i,np6_j,1,np6_e),
     $       np6_uc(np6_i,np6_j,1,np6_e),
     $       np6_vc(np6_i,np6_j,1,np6_e),
     $       v1mask(np6_i,np6_j,1,np6_e),
     $       v2mask(np6_i,np6_j,1,np6_e),
     $       bm1(np6_i,np6_j,1,np6_e),np6_terms
         enddo
         enddo
         do np6_j=1,ly2
         do np6_i=1,lx2
            np6_pl=0.0
            if (np6_phase.eq.2)
     $         np6_pl=np6_phi(np6_i,np6_j,1,np6_e)
            write(np6_f2,'(7i10,1p7e25.16)')
     $       istep,np6_phase,lglel(np6_e),np6_i,np6_j,
     $       np6_ip(np6_i,np6_j,1,np6_e),
     $       np6_cp(np6_i,np6_j,1,np6_e),time,
     $       xm2(np6_i,np6_j,1,np6_e),ym2(np6_i,np6_j,1,np6_e),
     $       pr(np6_i,np6_j,1,np6_e),
     $       np6_pb(np6_i,np6_j,1,np6_e),
     $       bm2(np6_i,np6_j,1,np6_e),np6_pl
         enddo
         enddo
      enddo
      if (np6_open) then
         close(np6_f1)
         close(np6_f2)
      endif
      return
      end
