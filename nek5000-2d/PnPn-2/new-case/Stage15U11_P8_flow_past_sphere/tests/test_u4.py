#!/usr/bin/env python3
"""Recreate U4 source from executed U3, compile entire session with serial shim,
 then test actual element bank, sparse coarse factor, and shared GS operations."""
from pathlib import Path
import hashlib,sys,subprocess,tempfile,shutil,os
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'tools'),str(root/'tools/u2_overlay')]
from u4_patch import patch_sources
with tempfile.TemporaryDirectory() as td:
 d=Path(td);src=d/'src';shutil.copytree(root/'tests/u3_baseline_src',src);patch_sources(src)
 for p in src.iterdir():assert p.read_bytes()==(root/'core/physalis'/p.name).read_bytes(),p.name
 print('ACTUAL_U3_HASHES_AND_U4_REPRODUCIBILITY_PASS',flush=True)
 flags=['gfortran','-O2','-g','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none','-fno-fast-math']
 order='stage14_tensor stage14_dist_assembly stage14_tensor_gs stage14_coupled_gs stage14_fgmres stage14p_coarse stage14o_pre stage14o_lu stage15u3_patch stage14q_history serial_comm stage15_monitor solver_session full_p8'.split()
 for name in order:subprocess.run(flags+['-c',str(src/(name+'.f90'))],cwd=d,check=True)
 print('FULL_SESSION_SERIAL_INTERFACE_COMPILE_PASS (MPI field writer not compiled)',flush=True)
 subprocess.run(['gcc','-O2','-c',str(src/'serial_gs.c')],cwd=d,check=True)
 objs='stage14_tensor stage14_dist_assembly stage14_tensor_gs stage14p_coarse stage14o_pre serial_comm serial_gs'.split()
 subprocess.run(flags+[str(root/'tests/test_u4.f90'),*[x+'.o' for x in objs],'-o','test'],cwd=d,check=True)
 subprocess.run([str(d/'test')],cwd=d,check=True)
# Block algebra: exact B_e and exact Schur are a synthetic identity check, not CFD.
rng=np.random.default_rng(1704);worst=0.
for i in range(20):
 e=16;p=5;A=rng.normal(size=(e,e))*.03+np.eye(e)*2
 E=rng.normal(size=(e,p));P=rng.normal(size=(p,e));D=np.eye(p)*7+rng.normal(size=(p,p))*.1
 be=rng.normal(size=e);bp=rng.normal(size=p);v=np.linalg.solve(A,be)
 x=np.linalg.solve(D-P@np.linalg.solve(A,E),bp-P@v);y=v-np.linalg.solve(A,E@x)
 ref=np.linalg.solve(np.block([[A,E],[P,D]]),np.r_[be,bp]);worst=max(worst,np.linalg.norm(np.r_[y,x]-ref)/np.linalg.norm(ref))
assert worst<1e-12
print('BLOCK_UPPER_CORRECTION_SYNTHETIC_EXACT_IDENTITY_PASS',worst)
