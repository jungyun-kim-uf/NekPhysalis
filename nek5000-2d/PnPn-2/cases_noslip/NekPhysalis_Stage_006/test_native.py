#!/usr/bin/env python3
"""Compiled serial stub fixture for real Stage005 routines, not Nek/MPI."""
import tempfile,subprocess,json
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi
from local_gate import nodes,DEGREES
from prepare import make_case,CASES,ranks_for
from generate005 import patch_core
HERE=Path(__file__).resolve().parent
TOTAL='''c     Existing Nek TSTEP declaration; regression for HPC compile error.
      real pi
      common /tstep3/ pi
      real xm1(lx1,ly1,lz1,lelv),ym1(lx1,ly1,lz1,lelv)
      real xm2(lx2,ly2,lz2,lelv),ym2(lx2,ly2,lz2,lelv)
      real vx(lx1,ly1,lz1,lelv),vy(lx1,ly1,lz1,lelv)
      real pr(lx2,ly2,lz2,lelv),time
      integer nelv,nid,istep,lastep,lglel(lelv)
      logical ifaxis,ifrzer(lelv)
      real zgm1(lx1,3),zgm2(lx2,3),zam1(lx1),zam2(lx2)
      common /fixture_grid/ zgm1,zgm2,zam1,zam2,ifrzer
      common /fixture/ xm1,ym1,xm2,ym2,vx,vy,pr,time,
     $ nelv,nid,istep,lastep,lglel,ifaxis
'''
STUB='''      integer function iglmin(i,n)
      integer i,n
      iglmin=i
      end
      subroutine gop(a,w,op,n)
      integer n
      real a(n),w(n)
      character*(*) op
      end
      subroutine rzero(a,n)
      integer n,i
      real a(n)
      do i=1,n
         a(i)=0
      enddo
      end
      subroutine copy(a,b,n)
      integer n,i
      real a(n),b(n)
      do i=1,n
         a(i)=b(i)
      enddo
      end
      subroutine exitt
      stop 3
      end
'''
MAIN='''      program test
      include 'SIZE'
      include 'TOTAL'
      integer i,j,e,k,ng,el(48),n
      real xx(48),yy(48),wx(lx1,48),wy(ly1,48)
      real px(lx2,48),py(ly2,48),vals(4,48)
      real x(lx1),y(lx1),x2(lx2),y2(lx2),h
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      read(*,*) h
      pi=3.141592653589793d0
      phys_zp=h
      phys_a=0.4*h
      read(*,*) x
      read(*,*) y
      read(*,*) x2
      read(*,*) y2
      read(*,*) xx
      read(*,*) yy
      nelv=2
      nid=0
      istep=1
      lastep=0
      time=0.1
      ifaxis=.true.
      ifrzer=.true.
      zgm1(:,1)=2*x-1
      zgm2(:,1)=2*x2-1
      zam1=2*y-1
      zam2=2*y2-1
      lglel(1)=2
      lglel(2)=1
      do e=1,2
      do j=1,ly1
      do i=1,lx1
         xm1(i,j,1,e)=h*(e-1+x(i))
         ym1(i,j,1,e)=h*y(j)
         vx(i,j,1,e)=(xm1(i,j,1,e)/h)**2
     $        +0.3*(ym1(i,j,1,e)/h)**2
         vy(i,j,1,e)=xm1(i,j,1,e)*ym1(i,j,1,e)/h**2
      enddo
      enddo
      do j=1,ly2
      do i=1,lx2
         xm2(i,j,1,e)=h*(e-1+x2(i))
         ym2(i,j,1,e)=h*y2(j)
         pr(i,j,1,e)=xm2(i,j,1,e)/h
     $        -0.4*ym2(i,j,1,e)/h+e
      enddo
      enddo
      enddo
      call np005_setup(48,xx,yy,el,wx,wy,px,py)
      call np005_eval(48,el,wx,wy,px,py,vx,vy,pr,vals)
      do k=1,48
         write(*,'(4es26.17)') vals(:,k)
      enddo
c     Also execute actual extraction wrapper in both modes.
      call np005_extract(48,xx,yy,vals(1,:),vals(2,:),
     $                    vals(3,:),1)
      call np005_wall_phase(vx,vy,0)
      vx=vx+0.125
      vy=vy-0.25
      call np005_wall_phase(vx,vy,1)
      if (pi.ne.3.141592653589793d0) stop 4
      end
'''
rng=np.random.default_rng(599);worst=0;count=0;wallworst=0;wallcount=0
with tempfile.TemporaryDirectory() as td:
 t=Path(td);(t/'TOTAL').write_text(TOTAL);(t/'stub.f').write_text(STUB);(t/'main.f').write_text(MAIN)
 # Reproduce original compile error with TSTEP-like declaration.
 old=(HERE/'np005_native.f').read_text().replace('np005_pi','pi')
 (t/'old.f').write_text(old)
 for P in DEGREES:
  (t/'SIZE').write_text(f'      integer lx1,ly1,lz1,lx2,ly2,lz2,lelv,ldim\n      parameter(lx1={P+1},ly1=lx1,lz1=1,lx2={P-1},ly2=lx2,\n     $ lz2=1,lelv=2,ldim=2)\n')
  if P==3:
   bad=subprocess.run(['gfortran','-fdefault-real-8','-std=legacy','-I'+str(t),'-c',str(t/'old.f'),'-o',str(t/'old.o')],capture_output=True,text=True)
   assert bad.returncode!=0 and 'already has basic type' in bad.stderr,bad.stderr
   print('Original pi declaration reproduces HPC compiler conflict; corrected source must compile with TSTEP-like fixture.')
  exe=t/'check';subprocess.run(['gfortran','-fdefault-real-8','-fdefault-double-8','-std=legacy','-fcheck=all','-I'+str(t),str(HERE/'np005_native.f'),str(t/'stub.f'),str(t/'main.f'),'-o',str(exe)],check=True,capture_output=True)
  for h in [1.,.5,.25]:
   x=(nodes(P,False)+1)/2;y=(nodes(P,True)+1)/2;x2=(roots_jacobi(P-1,0,0)[0]+1)/2;y2=(roots_jacobi(P-1,0,1)[0]+1)/2
   xx=rng.uniform(0,2,48);yy=rng.uniform(0,1,48);xx[:3]=[0,1,2];yy[:3]=[0,.5,1];ref=np.c_[xx**2+.3*yy**2,xx*yy,xx-.4*yy+np.where(xx<1,1,2),np.ones(48)]
   (t/'stage005_wall_phase.dat').unlink(missing_ok=True)
   inp='\n'.join(' '.join(map(str,np.atleast_1d(z))) for z in [h,x,y,x2,y2,h*xx,h*yy])+'\n';out=subprocess.run([str(exe)],input=inp.encode(),cwd=t,capture_output=True,check=True);a=np.fromstring(out.stdout.decode(),sep=' ').reshape(48,4);err=np.max(abs(a-ref));assert err<2e-12,(P,h,err);count+=len(xx);worst=max(worst,err)
   w=np.loadtxt(t/'stage005_wall_phase.dat');assert w.shape==(384,8)
   assert np.array_equal(w[:,1],np.repeat([0,1],192))
   theta=np.pi*(np.arange(192)+.5)/192
   xxw=1+.4*np.cos(theta);yyw=.4*np.sin(theta)
   wr=np.c_[xxw**2+.3*yyw**2,xxw*yyw]
   errw=max(np.max(abs(w[:192,4:6]/h-np.c_[xxw,yyw])),np.max(abs(w[:,6:8]-np.vstack([wr,wr+[.125,-.25]]))))
   assert errw<2e-12,(P,h,errw);wallworst=max(wallworst,errw);wallcount+=len(w)
 print(f'Wall-phase pre/post execution: {wallcount} points, max abs {wallworst:.3e}; shared pi unchanged.')
 print(f'Compiled native M1/M2 direct evaluator: {count} points, max abs {worst:.3e}; all 12 P, 3 h, interface tie owner and pressure jump tested.')
 for P in DEGREES:
  c=t/f'P{P:02d}';make_case(c,P,'extension_native_core',1e-5,1000,{n:b'mock fixture\n' for n in ['set.box','set.re2','set.ma2','makenek']});m=json.loads((c/'CASE_META.json').read_text());r=ranks_for(P);assert m['ranks']==r;assert f'parameter (lpmin={r})' in (c/'SIZE').read_text();sl=(c/'probe.slurm').read_text();assert f'EXPECTED_RANKS={r}' in sl and f'--ntasks={r}' in sl and f'-np {r}' in sl;subprocess.run(['bash','-n',str(c/'probe.slurm')],check=True)
 for P,k,dt,steps in CASES:
  c=t/f'P{P:02d}_{k}';make_case(c,P,k,dt,steps,{n:b'mock fixture\n' for n in ['set.box','set.re2','set.ma2','makenek']});s=(c/'set.usr').read_text();assert 'bdta_codff' not in s;assert s.count('      call np005_extract(')==1;assert s.count('      subroutine np005_extract(')==1;assert all(len(l)<=72 for l in s.splitlines() if l.strip() and l[0].lower() not in ('c','!','*') and ('np005_' in l));
 print('All 12 P generation fixtures and five default case fixtures passed; rank policy verified.')
 core=t/'core';core.mkdir();f=core/'induct.f';f.write_text('      subroutine incomprn (ux,uy,uz,up)\n      call opadd2cm (ux ,uy ,uz ,dv1,dv2,dv3, dtb )\n      end\n');d=patch_core(core);assert 'np005_wall_phase(ux,uy,0)' in d and 'np005_wall_phase(ux,uy,1)' in d;print('Core patch anchor and order fixture PASS (actual original core hash checked on HPC).')
