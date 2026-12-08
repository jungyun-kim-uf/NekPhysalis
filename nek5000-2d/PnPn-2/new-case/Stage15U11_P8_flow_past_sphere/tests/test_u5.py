#!/usr/bin/env python3
"""Local serial compile of entire session + synthetic numerical tests; not MPI CFD."""
from pathlib import Path
import subprocess,tempfile,hashlib
root=Path(__file__).resolve().parents[1];src=root/'core/physalis'
flags=['gfortran','-O2','-g','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none','-fno-fast-math']
with tempfile.TemporaryDirectory() as td:
 d=Path(td)
 for name in 'stage14_tensor stage14_dist_assembly stage14_tensor_gs stage14_coupled_gs stage14_fgmres stage14p_coarse stage14o_pre stage14o_lu stage15u3_patch stage14q_history serial_comm stage15_monitor stage15u6_predict solver_session full_p8'.split():
  subprocess.run(flags+['-c',str(src/(name+'.f90'))],cwd=d,check=True)
 print('FULL_SESSION_SERIAL_INTERFACE_COMPILE_PASS',flush=True)
 subprocess.run(flags+[str(root/'tests/test_u5.f90'),'stage14_fgmres.o','-o','test_u5'],cwd=d,check=True)
 subprocess.run([str(d/'test_u5')],cwd=d,check=True)
 subprocess.run(['gcc','-O2','-c',str(src/'serial_gs.c')],cwd=d,check=True)
 objs='stage14_tensor stage14_dist_assembly stage14_tensor_gs stage14p_coarse stage14o_pre serial_comm serial_gs'.split()
 subprocess.run(flags+[str(root/'tests/test_u4.f90'),*[x+'.o' for x in objs],'-o','test_u4'],cwd=d,check=True)
 subprocess.run([str(d/'test_u4')],cwd=d,check=True)
