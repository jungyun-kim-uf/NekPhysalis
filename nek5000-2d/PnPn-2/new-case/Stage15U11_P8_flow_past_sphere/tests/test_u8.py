from pathlib import Path
import tempfile,subprocess
import numpy as np
root=Path(__file__).resolve().parents[1];src=root/'core/physalis'
flags=['gfortran','-O2','-g','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none','-fno-fast-math']
with tempfile.TemporaryDirectory() as td:
 d=Path(td)
 order='stage14_tensor stage14_dist_assembly stage14_tensor_gs stage14_coupled_gs stage14_fgmres stage14p_coarse stage14o_pre stage14o_lu stage15u3_patch stage14q_history stage15_monitor stage15u6_predict'.split()
 for f in order:subprocess.run(flags+['-c',str(src/(f+'.f90'))],cwd=d,check=True)
 subprocess.run(flags+['-c',str(root/'tests/u7_serial_comm.f90'),str(root/'tests/u7_mock_crs.f90')],cwd=d,check=True)
 subprocess.run(flags+['-c',str(src/'solver_session.f90'),str(src/'full_p8.f90')],cwd=d,check=True)
 print('FULL_U8_SESSION_SERIAL_INTERFACE_COMPILE_PASS',flush=True)
 subprocess.run(['gcc','-O2','-c',str(src/'serial_gs.c')],cwd=d,check=True)
 objs='stage14_dist_assembly stage14_tensor stage14_tensor_gs stage14_coupled_gs u7_serial_comm serial_gs'.split()
 subprocess.run(flags+[str(root/'tests/test_u8.f90'),*[x+'.o' for x in objs],'-o','test'],cwd=d,check=True)
 subprocess.run([str(d/'test')],cwd=d,check=True)
# Independent emulation of global reduction: duplicate port IDs across ranks, empty maps, separate S and T.
rng=np.random.default_rng(158);n=137;ni=71;J=rng.standard_normal((n,n));T=rng.standard_normal((ni,n));S=rng.standard_normal((ni,n));err=0
for k in range(20):
 x=rng.standard_normal(n);rr=[];yy=[]
 for rank in range(32):
  ids=rng.choice(ni,size=0 if rank%4==0 else 15,replace=False);r=np.zeros(ni);r[ids]=rng.standard_normal(len(ids));rr.append(r);sl=slice(rank*n//32,(rank+1)*n//32);yy.append(J[:,sl]@x[sl]+S[ids].T@r[ids]);assert np.allclose(T[ids]@x,(T@x)[ids],rtol=1e-12,atol=1e-12)
 ref=J@x+S.T@sum(rr);out=sum(yy);err=max(err,np.linalg.norm(ref-out)/np.linalg.norm(ref))
assert err<5e-12
print('EMULATED_32_RANK_COMPACT_REACTION_PASS',err)
