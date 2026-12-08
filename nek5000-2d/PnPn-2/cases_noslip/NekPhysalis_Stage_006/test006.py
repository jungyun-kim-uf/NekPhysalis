#!/usr/bin/env python3
"""Actual fixed-form kernels with serial fixture, not native Nek build."""
import ast,tempfile,subprocess,json
from pathlib import Path
import numpy as np
from local006 import core_pressure,setup,DEGREES
from prepare import make_case,CASES,ranks_for
from generate import source,patch_core
HERE=Path(__file__).resolve().parent
s=ast.parse((HERE/'test_native.py').read_text()); const={n.targets[0].id:ast.literal_eval(n.value) for n in s.body if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id in ('TOTAL','STUB')}
TOTAL=const['TOTAL']+'''      real param(200),bfx(lx1,ly1,lz1,lelv)
      real bfy(lx1,ly1,lz1,lelv),bm1(lx1,ly1,lz1,lelv)
      real bm2(lx2,ly2,lz2,lelv)
      real v1mask(lx1,ly1,lz1,lelv),v2mask(lx1,ly1,lz1,lelv)
      common /fixture_extra/ param,bfx,bfy,bm1,bm2,v1mask,v2mask
'''
STUB=const['STUB']+'''      real function glmin(x,n)
      real x
      integer n
      glmin=x
      end
      real function glmax(x,n)
      real x
      integer n
      glmax=x
      end
      integer function iglsum(i,n)
      integer i,n
      iglsum=i
      end
'''
MAIN='''      program check
      include 'SIZE'
      include 'TOTAL'
      integer i,j,e,k,im(lx1,ly1,lz1,lelv)
      integer cm(lx1,ly1,lz1,lelv),ip(lx2,ly2,lz2,lelv)
      integer cp(lx2,ly2,lz2,lelv),dir
      real uc(lx1,ly1,lz1,lelv),vc(lx1,ly1,lz1,lelv)
      real wc(lx1,ly1,lz1,lelv),pb(lx2,ly2,lz2,lelv)
      real phi(lx2,ly2,lz2,lelv),savephi(lx2,ly2,lz2,lelv)
      real p8(8),f8(8),pr8(8),fr8(8),a,rc,zz,rr,pp
      real xp,yp,zp,up,vp,wp,ox,oy,oz,rhop
      common /physalis_particle/ xp,yp,zp,up,vp,wp,ox,oy,oz,a,rhop
      common /physalis_masks_u/ im,cm
      common /physalis_masks_p/ ip,cp
      common /physalis_bc_u/ uc,vc,wc
      common /physalis_bc_p/ pb
      common /phys_cage_phi_bc/ phi,dir
      common /s35ad_lamb8/ p8,f8,pr8,fr8
      read(*,*) rc
      read(*,*) p8,f8
      read(*,*) xm1,ym1,xm2,ym2,im,cm,ip,cp
      pi=3.141592653589793d0
      a=1.0
      xp=0
      yp=0
      zp=0
      up=0
      vp=0
      wp=0
      ox=0
      oy=0
      oz=0
      rhop=1
      param(1)=1
      param(2)=0.02
      nelv=2
      nid=0
      istep=1
      lastep=0
      time=0.01
      ifaxis=.true.
      lglel(1)=1
      lglel(2)=2
      vx=xm1
      vy=ym1
      uc=vx
      vc=vy
      wc=0
      bm1=1
      bm2=1
      v1mask=1
      v2mask=1
      bfx=0.1
      bfy=0.2
      pr=0.03
      pb=0
      phi=0
      do e=1,2
      do j=1,ly2
      do i=1,lx2
         if (cp(i,j,1,e).eq.1) then
            zz=xm2(i,j,1,e)
            rr=ym2(i,j,1,e)
            call np006_pcore(zz,rr,rc,p8,f8,0.0004d0,pp)
            pb(i,j,1,e)=pp
            phi(i,j,1,e)=0.25
         endif
      enddo
      enddo
      enddo
      savephi=phi
      call np006_pressure_lift(pr,0.01d0,0.02d0,0)
      if (maxval(abs(phi-savephi)).gt.0.0) stop 11
      call np006_pressure_lift(pr,0.01d0,0.02d0,1)
      savephi=phi
      pr=pr+2.5
      call np006_pressure_lift(pr,0.01d0,-2.48d0,1)
      if (maxval(abs(phi-savephi)).gt.1.0d-13) stop 12
      if (pi.ne.3.141592653589793d0) stop 13
      do e=1,2
      do j=1,ly2
      do i=1,lx2
         write(*,'(es26.17)') phi(i,j,1,e)
      enddo
      enddo
      enddo
      call np006_snapshot(0,vx,vy,vx,vy,vx,vy)
      call np006_snapshot(1,vx,vy,vx,vy,vx,vy)
      call np006_snapshot(2,vx,vy,vx,vy,vx,vy)
      do k=1,100
         read(*,*) zz,rr
         call np006_pcore(zz,rr,rc,p8,f8,0.0004d0,pp)
         write(*,'(es26.17)') pp
      enddo
      end
'''

def main():
 rng=np.random.default_rng(6);err=0;gerr=0;count=0;nodes_total=0
 with tempfile.TemporaryDirectory() as td:
  t=Path(td);(t/'TOTAL').write_text(TOTAL);(t/'stub.f').write_text(STUB);(t/'main.f').write_text(MAIN)
  s=(HERE/'u20_original.usr').read_text();i=s.index('      subroutine s35ad_y0(');j=s.index('\n      end\n',i)+len('\n      end\n');(t/'y0.f').write_text(s[i:j])
  for P in DEGREES:
   (t/'SIZE').write_text(f'      integer lx1,ly1,lz1,lx2,ly2,lz2,lelv,ldim\n      parameter(lx1={P+1},ly1=lx1,lz1=1,lx2={P-1},ly2=lx2,\n     $ lz2=1,lelv=2,ldim=2)\n')
   exe=t/'check';q=subprocess.run(['gfortran','-fdefault-real-8','-fdefault-double-8','-std=legacy','-fcheck=all','-I'+str(t),str(HERE/'np006_pressure.f'),str(HERE/'np006_snapshot.f'),str(t/'stub.f'),str(t/'y0.f'),str(t/'main.f'),'-o',str(exe)],capture_output=True,text=True);assert q.returncode==0,q.stderr
   d=setup(P);ids=d['I'];z=d['z'];r=d['r'];xm=np.concatenate([z[i] for i in ids]);ym=np.concatenate([r[i] for i in ids]);im=np.concatenate([d['inside'][i] for i in ids]);cm=np.concatenate([d['cage'][i] for i in ids]);pz,pr,pc,ip,rc=d['pz'],d['pr'],d['pcage'],d['pins'],d['rc'];co=np.array([-215.,292.,224.,-61.,-84.,10.]);P8=np.r_[co[::2],np.zeros(5)];F8=np.r_[co[1::2],np.zeros(5)];qz=rng.uniform(-1.2,1.2,100);qr=rng.uniform(0,1.2,100);qz[0]=0;qr[0]=0;qz[1]=rc;qr[1]=0
   for f in t.glob('stage006*.dat'):f.unlink()
   inp='\n'.join(' '.join(map(str,np.atleast_1d(a))) for a in [rc,P8,F8,xm,ym,pz,pr,im.astype(int),cm.astype(int),ip.astype(int),pc.astype(int),*np.c_[qz,qr]])+'\n';out=subprocess.run([str(exe)],input=inp,text=True,cwd=t,capture_output=True);assert out.returncode==0,(P,out.stderr,out.stdout)
   got=np.fromstring(out.stdout,sep=' ');ref=core_pressure(qz,qr,co,rc,2);e=np.max(abs(got[len(pz):]-ref));err=max(err,e);assert e<2e-12,(P,e)
   v=np.zeros(len(pz));v[pc]=.25;deep=ip&~pc;v[deep]=(core_pressure(pz[deep],pr[deep],co,rc,2)-.02-.03)*.01;ee=np.max(abs(got[:len(pz)]-v));gerr=max(gerr,ee);assert ee<2e-12,(P,ee)
   a=np.loadtxt(t/'stage006_m1_rank00000000.dat');b=np.loadtxt(t/'stage006_m2_rank00000000.dat');assert a.shape==(6*(P+1)**2,25),(P,a.shape);assert b.shape==(6*(P-1)**2,14),(P,b.shape);nodes_total+=len(a)+len(b);count+=100
   c=t/f'P{P:02d}';make_case(c,P,'extension_native_core',1e-5,500,{n:b'mock fixture\n' for n in ['set.box','set.re2','set.ma2','makenek']});m=json.loads((c/'CASE_META.json').read_text());assert m['ranks']==ranks_for(P);assert '      call np006_pressure_lift(up,scaledt,st27_rawmean,\n     $ 1)' in (c/'set.usr').read_text();subprocess.run(['bash','-n',str(c/'probe.slurm')],check=True)
  for P,k,dt,n in CASES:
   c=t/f'P{P:02d}_{k}';make_case(c,P,k,dt,n,{a:b'mock fixture\n' for a in ['set.box','set.re2','set.ma2','makenek']});r=(c/'set.usr').read_text();assert ('     $ 1)' if k.endswith('core') else '     $ 0)') in r[r.index('      call np006_pressure_lift(up,scaledt'):][:90]
  # Verified anchors taken from current repo planx.f; not complete core.
  c=t/'core';c.mkdir();(c/'induct.f').write_text('      subroutine incomprn (ux,uy,uz,up)\n      call opadd2cm (ux ,uy ,uz ,dv1,dv2,dv3, dtb )\n      end\n');(c/'planx.f').write_text('      SUBROUTINE PLAN3 (IGEOM)\n         call opadd2  (vx,vy,vz,dv1,dv2,dv3)\n         call incomprn(vx,vy,vz,pr)\n      END\n      subroutine cresvif (resv1,resv2,resv3,h1,h2)\n      CALL OPSUB2  (RESV1,RESV2,RESV3,W1,W2,W3)\n      end\n');diff=patch_core(c);assert all(f'call np006_snapshot({p}' in diff for p in (0,1,2));print('Core patch anchors PASS; actual original full core SHA check on HPC.')
 print(f'P3-P24 compiled: {count} pressure point comparisons max {err:.3e}; deep lift max {gerr:.3e}; gauge shift and unchanged cage/free values PASS; {nodes_total} snapshot rows; 12 order and 5 case generation fixtures PASS.')
if __name__=='__main__':main()
