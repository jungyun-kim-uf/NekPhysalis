STAGE9T: four controlled pressure-source experiments from archived 9R
All cases use 32 MPI ranks, 40000 steps, dt=2e-5, cold start.
No old case is modified. No independent trace or IBM forcing.
Experimental pressure RHS ablations only, not a validated physical method.

Run from the existing HPC research root. Unzip the package into its own
Stage9T directory so dependencies do not overwrite your existing modules:
  unzip -n Stage9T.zip
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 Stage9T/NekPhysalis_stage9T_four_32.py prepare \
    --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL \
    --out ORIGINAL_PHYSALIS_9T_FOUR_32_FULL
  bash Stage9T/submit_Stage9T.sh
  squeue -u "$USER"

The prepare command requires exact archived 32-rank 9R source (166 manifest
entries), completed checkpoints 2 and 4, coefficient history and BF NPZ
(default previous root/bf_reference_t0p4.npz). An alternate exact BF NPZ path
can be supplied with --bf-npz; do not pass an empty variable.
The output directory must not exist. If a partial submission occurs,
inspect ST9T_JOB_ID and squeue before submitting remaining jobs manually.
Do not delete any earlier case.

After full runs or if a case terminates early:
  python3 Stage9T/NekPhysalis_stage9T_four_32.py analyze \
    --out ORIGINAL_PHYSALIS_9T_FOUR_32_FULL
  python3 Stage9T/NekPhysalis_stage9T_four_32.py collect \
    --out ORIGINAL_PHYSALIS_9T_FOUR_32_FULL \
    --archive NEKPHYSALIS_STAGE9T_FOUR_32_RESULTS.tar.gz

Source diagnostic columns (st9t_source_history.dat, no header):
step mode interior local copies time explicit interior mass norm
viscous interior mass norm removed source mass norm free volume RHS change norm.
The last norm omits boundary terms and ORTHO, is NOT a full pressure residual.
Existing sm_pressure_history.dat remains the true free pressure solve residual.
A low solver residual does not guarantee physical accuracy.

Modes: 1 suppress BFX/BFY density-scaled source only; 2 suppress WA1/WA2
viscous contribution only; 3 suppress both; 4 multiply both by smoothstep
3(s/a)^2-2(s/a)^3 inside the particle. Outside nodes unchanged before assembly.
Neither BFX/BFY nor the actual velocity solve is altered. Hard suppression
also removes time history contributions, so this may harm cancellation
and stability. Smoothstep is an experimental robustness check, not a
derived cut-cell quadrature or physically validated solid model.

Verification: full set.usr objects for four modes and plan4.f object compiled
using archived includes and local PARALLEL.default; full MPI build/link
and runtime have NOT been verified. Baseline reference samples and BF
comparison were recomputed from actual archived fields and saved BF data.
