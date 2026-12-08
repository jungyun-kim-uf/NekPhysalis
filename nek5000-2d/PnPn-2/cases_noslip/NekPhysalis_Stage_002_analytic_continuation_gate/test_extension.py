#!/usr/bin/env python3
from pathlib import Path
import tempfile,subprocess
import numpy as np
from minimum_energy_gate import extension
from local_gate import P_COEF,F_COEF
# Standalone stub follows U20 s35ad_y0 exactly for n=1..3.
y0='''      subroutine s35ad_y0(n,x,y,dy)
      integer n
      real x,y,dy,p,pm,st,fac
      if(n.eq.1) then
         p=x
         pm=1.0
      elseif(n.eq.2) then
         p=(3.0*x*x-1.0)/2.0
         pm=x
      else
         p=(5.0*x*x*x-3.0*x)/2.0
         pm=(3.0*x*x-1.0)/2.0
      endif
      fac=sqrt(float(2*n+1)/(16.0*atan(1.0)))
      st=sqrt(max(0.0,1.0-x*x))
      y=fac*p
      dy=0.0
      if(st.gt.1.0e-14) dy=fac*float(n)*(x*p-pm)/st
      end
'''
with tempfile.TemporaryDirectory() as d:
    src=Path(d)/'test.f';src.write_text(Path('np002_interior.f').read_text()+y0);lib=Path(d)/'test.so';subprocess.run(['gfortran','-shared','-fPIC','-fdefault-real-8','-fdefault-double-8','-std=legacy','-fcheck=all','-o',str(lib),str(src)],check=True)
    import ctypes as ct
    f=ct.CDLL(str(lib)).np002_interior_; f.argtypes=[ct.POINTER(ct.c_double)]*8
    rng=np.random.default_rng(218);s=np.r_[0.,1.,rng.random(2000)];x=np.r_[0.,1.,rng.uniform(-1,1,2000)];z=s*x;r=s*np.sqrt(1-x*x);p=np.r_[P_COEF,np.zeros(5)];q=np.r_[F_COEF,np.zeros(5)];ptr=lambda a:a.ctypes.data_as(ct.POINTER(ct.c_double));v=[]
    for zz,rr in zip(z,r):
        zz=ct.c_double(zz);rr=ct.c_double(rr);a=ct.c_double(1);nu=ct.c_double(.02);uz=ct.c_double();ur=ct.c_double();f(ct.byref(zz),ct.byref(rr),ct.byref(a),ct.byref(nu),ptr(p),ptr(q),ct.byref(uz),ct.byref(ur));v.append([uz.value,ur.value])
    e=float(np.max(abs(np.array(v)-extension(z,r,(6,1),0))));assert e<2e-10,e;print('Fortran vs Python, 2002 points, max error',e)
