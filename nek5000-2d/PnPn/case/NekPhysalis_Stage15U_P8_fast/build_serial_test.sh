#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/src"
gcc -O2 -c serial_gs.c
gfortran -O1 -ffree-line-length-none -fcheck=bounds stage14_tensor.f90 stage14_dist_assembly.f90 stage14_tensor_gs.f90 stage14_coupled_gs.f90 stage14_fgmres.f90 stage14p_coarse.f90 stage14o_pre.f90 stage14o_lu.f90 stage14q_history.f90 serial_comm.f90 stage15_monitor.f90 solver_session.f90 full_p8.f90 serial_gs.o -o ../full_p8_serial
