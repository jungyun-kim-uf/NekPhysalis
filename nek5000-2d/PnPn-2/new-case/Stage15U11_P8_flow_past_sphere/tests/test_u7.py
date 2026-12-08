from pathlib import Path
import tempfile,subprocess,hashlib
import numpy as np
from scipy.linalg import lu_factor,lu_solve
root=Path(__file__).resolve().parents[1];src=root/'core/physalis'
flags=['gfortran','-O2','-g','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none','-fno-fast-math']
with tempfile.TemporaryDirectory() as td:
 d=Path(td)
 order='stage14_tensor stage14_dist_assembly stage14_tensor_gs stage14_coupled_gs stage14_fgmres stage14p_coarse stage14o_pre stage14o_lu stage15u3_patch stage14q_history stage15_monitor stage15u6_predict'.split()
 for f in order:subprocess.run(flags+['-c',str(src/(f+'.f90'))],cwd=d,check=True)
 subprocess.run(flags+['-c',str(root/'tests/u7_serial_comm.f90'),str(root/'tests/u7_mock_crs.f90')],cwd=d,check=True)
 subprocess.run(flags+['-c',str(src/'solver_session.f90'),str(src/'full_p8.f90')],cwd=d,check=True)
 print('FULL_U7_SESSION_SERIAL_INTERFACE_COMPILE_PASS',flush=True)
 subprocess.run(['gcc','-O2','-c',str(src/'serial_gs.c')],cwd=d,check=True)
 objs='stage14_dist_assembly stage14p_coarse stage14o_pre stage14o_lu stage15u3_patch u7_serial_comm u7_mock_crs serial_gs'.split()
 subprocess.run(flags+[str(root/'tests/test_u7.f90'),*[x+'.o' for x in objs],'-llapack','-lblas','-o','test'],cwd=d,check=True)
 subprocess.run([str(d/'test')],cwd=d,check=True)
 p=subprocess.run([str(d/'test'),'bad'],cwd=d,text=True,capture_output=True)
 assert p.returncode!=0 and 'coarse Galerkin/LU mismatch' in p.stderr,(p.stdout,p.stderr)
 print('MISMATCHED_COARSE_LU_REJECTED_BEFORE_XXT_SETUP',flush=True)
# independent emulated 32 rank partition. Two cache applications versus fused.
rng=np.random.default_rng(151507);worst=0.;res=0.
for n in [63,96,265,343]:
 K=rng.normal(0,.01,(n,n))+np.eye(n)*3;K[[0,1]]=K[[1,0]]
 row=rng.uniform(.1,2,n);col=rng.uniform(.1,2,n);G=row[:,None]*K*col[None,:];fac=lu_factor(G);sl=[slice(i*n//32,(i+1)*n//32) for i in range(32)]
 F=[lu_solve(fac,np.eye(n)[:,s]) for s in sl];B=[f+lu_solve(fac,np.eye(n)[:,s]-G@f) for f,s in zip(F,sl)]
 for j in range(5):
  r=rng.normal(size=n);v=row*r;d=sum(f@v[s] for f,s in zip(F,sl));e=v-G@d;ref=col*(d+sum(f@e[s] for f,s in zip(F,sl)));x=col*sum(f@v[s] for f,s in zip(B,sl));worst=max(worst,np.linalg.norm(x-ref)/np.linalg.norm(ref));res=max(res,np.linalg.norm(K@x-r)/np.linalg.norm(r))
assert max(worst,res)<1e-12
print('EMULATED_32_PARTITION_FUSED_PATCH_PASS',worst,res)
