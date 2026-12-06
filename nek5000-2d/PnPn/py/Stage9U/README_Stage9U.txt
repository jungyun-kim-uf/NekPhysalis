Stage9U — experimental masked momentum-consistent continuity defect correction
Requires Python3 + numpy + scipy, bundled files in this directory, exact 9R 32-rank source and BF NPZ.
No previous case is modified. Do not use a completed or partially built output directory again.
From the existing HPC research working directory:
  unzip -n Stage9U.zip
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 Stage9U/NekPhysalis_stage9U_masked_defect_32.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_9U_SMOKE_32 --smoke
  bash Stage9U/submit_Stage9U.sh ORIGINAL_PHYSALIS_9U_SMOKE_32
After the four smoke jobs finish, inspect QH_COMPLETE (1000 32), qh_runtime.log, su9u_defect_history.dat, and run:
  python3 Stage9U/NekPhysalis_stage9U_masked_defect_32.py analyze --out ORIGINAL_PHYSALIS_9U_SMOKE_32
Do not proceed on a failed invariant, zero useful correction, or unstable smoke run.
For full jobs (only after runtime validation):
  python3 Stage9U/NekPhysalis_stage9U_masked_defect_32.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_9U_FOUR_32_FULL
  bash Stage9U/submit_Stage9U.sh ORIGINAL_PHYSALIS_9U_FOUR_32_FULL
  python3 Stage9U/NekPhysalis_stage9U_masked_defect_32.py analyze --out ORIGINAL_PHYSALIS_9U_FOUR_32_FULL
  python3 Stage9U/NekPhysalis_stage9U_masked_defect_32.py collect --out ORIGINAL_PHYSALIS_9U_FOUR_32_FULL --archive NEKPHYSALIS_STAGE9U_FOUR_32_RESULTS.tar.gz
Optional --cases P8_U_GLOBAL_1 P8_U_CUT_1 etc. on prepare; submit uses actual configured cases.
Each case 32 MPI ranks, cold start; full 40000 steps dt=2e-5; smoke 1000 steps dt=2e-5.
Both pressure and velocity increments are solved, not prescribed; masks remain identical.
The original predictor PPE residual is not the final corrected pressure residual. Correction is
a preconditioned defect iteration, not an exact Schur complement solve.
Diagnostic columns (su9u_defect_history.dat):
step local_mode pass cut_elements cumulative_accepted time global_before global_after cut_before cut_after alpha pressure_direction_residual pressure_direction_rhs_norm axial_response_residual radial_response_residual fixed_increment_max trial_dp_max trial_du_max momentum_before momentum_after response_bound
Rows steps 1,2,3 and every 100, one row per pass. Global residual must not increase;
CUT also enforces local nonincrease. Actual momentum residual tested on recorded rows.
No guarantee of lower pointwise divergence, wall slip, pressure or BF error.
All four full and smoke inputs generated/checked locally; all four full user/core sources
compiled as gfortran objects with PARALLEL.default. Full MPI link/runtime NOT tested.
If prepare or runtime fails, preserve files/logs and report failure; do not relax guards.
