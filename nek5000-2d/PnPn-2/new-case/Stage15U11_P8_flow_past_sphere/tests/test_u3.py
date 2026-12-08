#!/usr/bin/env python3
from pathlib import Path
import hashlib,sys,tempfile,subprocess
import numpy as np
from scipy.linalg import lu_factor,lu_solve
P=Path(__file__).resolve().parent;R=P.parent
sys.path[:0]=[str(R/'tools'),str(R/'tools/u2_overlay')]
from u3_patch import fgmres_patch,coupled_patch
expected={'original_fgmres.f90':'8842393786bfeefcdb58e94f42ec0c1175a88c494fc4e38b592b3838ccf46bc9','original_lu.f90':'87fc4979bce69655342b3f013c63bc3e77026fbffff88896602235e066212b49'}
for f,h in expected.items():assert hashlib.sha256((P/f).read_bytes()).hexdigest()==h
with tempfile.TemporaryDirectory() as d:
 q=Path(d);(q/'fgmres.f90').write_text(fgmres_patch((P/'original_fgmres.f90').read_text()))
 cmd=['gfortran','-O2','-g','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none',str(P/'original_lu.f90'),str(R/'tools/stage15u3_patch.f90'),str(q/'fgmres.f90'),str(P/'test_u3.f90'),'-llapack','-lblas','-o',str(q/'test')]
 subprocess.run(cmd,cwd=d,check=True);subprocess.run([str(q/'test')],cwd=d,check=True)
# Independent 32-way column-partition arithmetic, no MPI or fixture claim.
rng=np.random.default_rng(21503);worst=0;worstj=0
for n in (63,96,265,343):
 K=rng.normal(0,.005,(n,n))+np.eye(n)*2
 K[[0,1]]=K[[1,0]]
 row=rng.uniform(.1,2,n);col=rng.uniform(.1,2,n)
 fac=lu_factor(row[:,None]*K*col[None,:]);slices=[slice(i*n//32,(i+1)*n//32) for i in range(32)]
 inv=[lu_solve(fac,np.eye(n)[:,sl]) for sl in slices]
 for k in range(4):
  rv=rng.normal(size=n);z=col*sum(a@(row[sl]*rv[sl]) for a,sl in zip(inv,slices));delta=row*(rv-sum(K[:,sl]@z[sl] for sl in slices));z+=col*sum(a@delta[sl] for a,sl in zip(inv,slices))
  ref=col*lu_solve(fac,row*rv);ref+=col*lu_solve(fac,row*(rv-K@ref))
  err=max(np.linalg.norm(z-ref)/np.linalg.norm(ref),np.linalg.norm(K@z-rv)/np.linalg.norm(rv));worst=max(worst,err);assert err<1e-12
  J=rng.normal(size=(n,n));x=rng.normal(size=n);y=J@x;ys=sum(J[:,sl]@x[sl] for sl in slices);err=np.max(np.abs(ys-y))/max(1,np.max(np.abs(y)));worstj=max(worstj,err);assert err<1e-12
print('EMULATED_32_PARTITION_PATCH_PASS max relative',worst)
print('EMULATED_32_PARTITION_J_PASS max scaled',worstj)
