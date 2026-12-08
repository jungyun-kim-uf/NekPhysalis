#!/usr/bin/env python3
import tempfile,subprocess,json,sys,re
from pathlib import Path
import numpy as np
from generate import kernel,source,MAPS
from prepare import CASES,make_case
from screen import mode
HERE=Path(__file__).resolve().parent
s=(HERE/'u20_original.usr').read_text();i=s.index('      subroutine s35ad_y0(');j=s.index('\n      end\n',i)+len('\n      end\n');y0=s[i:j]
hist=json.loads((HERE/'actual_coefficients.json').read_text());maps=json.loads((HERE/'maps.json').read_text());rng=np.random.default_rng(391)
with tempfile.TemporaryDirectory() as tmp:
 tmp=Path(tmp);pts=np.r_[np.array([[0,0],[1,0],[-1,0],[0,1],[0,.2]]),np.c_[np.cos(np.linspace(0,np.pi,1001)),np.sin(np.linspace(0,np.pi,1001))]*rng.uniform(0,1,(1001,1))];total=0;worst=0
 for P in MAPS:
  k=kernel(P);(tmp/'k.f').write_text(k+y0);exe=tmp/'kernel';(tmp/'main.f90').write_text('''program check
implicit none
real z,r,p(8),f(8),uz,ur
integer i,ios
 do
 read(*,*,iostat=ios) z,r,p(1:3),f(1:3)
 if(ios/=0)exit
 call np002_interior(z,r,1.0,0.02,p,f,uz,ur)
 write(*,'(2es25.16)')uz,ur
 end do
end program
''');subprocess.run(['gfortran','-fdefault-real-8','-fdefault-double-8','-std=legacy','-o',str(exe),str(tmp/'k.f'),str(tmp/'main.f90')],check=True)
  for co in hist.values():
   arr=np.array(co);inp=np.c_[pts,np.tile(arr[::2],(len(pts),1)),np.tile(arr[1::2],(len(pts),1))];text='\n'.join(' '.join(map(str,row)) for row in inp)+'\n';f=np.fromstring(subprocess.check_output([str(exe)],input=text.encode()).decode(),sep=' ').reshape(-1,2);ref=sum(co[j]*mode(pts[:,0],pts[:,1],j//2+1,a) for j,a in enumerate(maps[MAPS[P]]));err=np.max(abs(f-ref));worst=max(err,worst);total+=len(pts);assert err<1e-8,err
 print('Standalone compiled kernel vs Python:',total,'points, max abs',worst)
 for P,kind,dt,steps in CASES:
  c=tmp/f'P{P:02d}_{kind}';make_case(c,P,kind,dt,steps,{x:b'mock fixture only\n' for x in ['set.box','set.re2','set.ma2','makenek']});t=(c/'set.usr').read_text();assert len(t)>600000;assert t.count("file='stage004_coeff_phase.dat'")==1;assert 'bdta_codff' not in t;assert 'NP004 FATAL: beta mismatch' in t;assert f'parameter (lx1={P+1})' in (c/'SIZE').read_text();assert f'parameter (lxd={2*(P+1)})' in (c/'SIZE').read_text();assert 'parameter (lpmin=32)' in (c/'SIZE').read_text();assert (c/'STAGE12').read_bytes()==(HERE/'STAGE12').read_bytes();assert f'dt = {dt:.8e}' in (c/'set.par').read_text();assert all(len(x)<=72 for x in t.splitlines() if 'np004_' in x);assert t.count('      subroutine np002_interior(')==(kind!='rigid');print('Case generation fixture:',c.name,'PASS')
