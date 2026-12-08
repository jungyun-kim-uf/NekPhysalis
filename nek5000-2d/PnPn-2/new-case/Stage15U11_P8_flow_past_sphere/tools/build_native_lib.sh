#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir physalis_obj
cd physalis_obj
src=../core/physalis
files=(stage14_tensor.f90 stage14_dist_assembly.f90 stage14_tensor_gs.f90 stage14_coupled_gs.f90 stage14_fgmres.f90 stage14p_coarse.f90 stage14o_pre.f90 stage14o_lu.f90 stage15u3_patch.f90 stage14q_history.f90 smoke_comm_mpi.f90 stage15_monitor.f90 stage15u6_predict.f90 solver_session.f90 u2_collect_fields.f90 full_p8.f90)
# Do not inherit Nek's default-real-8 flag: U2 uses explicit real64 and
# MPI Fortran interfaces. Native Nek's own default REAL is separately 8B.
for f in "${files[@]}"; do
  mpifort -O3 -march=native -mcmodel=large -fno-fast-math -ffree-line-length-none -c "$src/$f"
done
ar rcs ../libphysalis_u2.a ./*.o
nm -g ../libphysalis_u2.a > ../physalis_symbols.txt
# The library must not define a competing main program or global reduction.
! grep -Eq ' [Tt] (MAIN__|main|gop_)$' ../physalis_symbols.txt
grep -Eq ' [Tt] u2_run_embedded_$' ../physalis_symbols.txt
