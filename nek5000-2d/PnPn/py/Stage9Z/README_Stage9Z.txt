Stage9Z -- frozen pressure/velocity response and coupled startup checks
=====================================================================
Source: exact original 9R 32-rank baseline, verified input manifest and
two FP64 fields at t=0.4,0.8; no edits to any existing case.
Requires Python 3, NumPy, SciPy, existing HPC Nek5000 toolchain.
Original 9R pressure/velocity operators, HN5, QE16, q/a=1.14, P8,
dt=2e-5, beta=.01, existing velocity ghost map and pressure masks.

DEFAULT: 4 independent ccmt 8-rank jobs (one diagnostic + three cold starts):
 P8_Z_FROZEN      first PLAN4 entry, four solved pressure lift responses
                  reference steps 20000 and 40000, C2 at s0 or at s=1.
                  The archived coefficient at step k-1 is the applied
                  coefficient; actual archived pressure target agreement
                  is independently checked modulo gauge. PPE RHS frozen,
                  pressure mask/gauge rows from real sm_lift_begin.
                  The BDF2 velocity response uses H du=-G dp at bd1=1.5,
                  with original velocity masks. This is NOT a restart,
                  a solved manufactured whole BVP or a new CFD trajectory.
                  It represents one hypothetical pressure/velocity solve
                  difference at fixed source and fixed coefficients.
                  No physical solution overwrite in original cases.
 P8_Z_BASE        exact 9R HARMONIC, 100 steps, same 8-core control.
 P8_Z_CORE_C2     C2 continuation below original pressure-cage min s0;
                  pressure cage targets remain original.
 P8_Z_SURFACE_C2  C2 continuation matched at actual sphere surface,
                  applied at ALL existing internal pressure constraints
                  including pressure cage; mask unchanged. Actual exterior
                  Lamb evaluation and extraction unchanged.
All coupled cases retain exact private PLAN4 file. No source masking,
no artificial forcing, no independent exact trace, no post-solve overwrite.

RUN FROM PROJECT ROOT:
 unzip -n Stage9Z.zip
 export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
 python3 Stage9Z/Stage9Z.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_9Z_CCMT8
 python3 Stage9Z/Stage9Z.py check --out ORIGINAL_PHYSALIS_9Z_CCMT8
 bash Stage9Z/submit_Stage9Z.sh ORIGINAL_PHYSALIS_9Z_CCMT8
 squeue -u "$USER"

Alternative: --frozen-only or --short-only; --cases selects coupled
cases. Each job uses one node, 8 tasks/node, account=ccmt, qos=ccmt.
No partition flag. Submission environment unsets SBATCH_ACCOUNT/QOS/PARTITION.
If submission partially succeeds do not rerun the whole submit script.
Check SZ_JOB_ID and manually submit only the remaining unsubmitted cases.

AFTER ALL JOBS:
 cat ORIGINAL_PHYSALIS_9Z_CCMT8/P8_Z_FROZEN/SZ_COMPLETE
 cat ORIGINAL_PHYSALIS_9Z_CCMT8/P8_Z_{BASE,CORE_C2,SURFACE_C2}/QH_COMPLETE
 python3 Stage9Z/Stage9Z.py analyze --out ORIGINAL_PHYSALIS_9Z_CCMT8
 python3 Stage9Z/Stage9Z.py collect --out ORIGINAL_PHYSALIS_9Z_CCMT8 --archive NEKPHYSALIS_STAGE9Z_CCMT8_RESULTS.tar.gz
Expected frozen marker: 4 frozen responses complete.
Expected coupled marker: 100 8 for each.
Analyze writes stage9z_analysis/stage9z_audit.json (fresh directory only).
An incomplete case is reported with an error. Collect still preserves
its diagnostics and logs. Return the archive even if a job fails.

FROZEN DIAGNOSTIC OUTPUT:
 sz_frozen_history.dat: 4 rows, 18 columns:
 mode, reference_step, kind, outer_fixed_local_copies, s0,
 particle_fixed_local_copies, cage_gauge_shift, pressure_rhs_norm,
 pressure_free_residual, pressure_fixed_error, pressure_shared_error,
 axial_rhs_norm, axial_response_residual, radial_rhs_norm,
 radial_response_residual, velocity_fixed_error, max_delta_p,
 max_delta_u_component.
 sz_frozen_rank*.dat: 8 files, total 1944 records, 16 columns:
 mode, element_id, i, j, z, r, internal_mark, cage_sel, outer_base_mask,
 old_target, new_target, lift, dp, du_z, du_r, active_pressure_mask.
 Output patch = six elements (71,72,73,74,232,233), all 81 nodes each.
 Only the actual pressure lift difference and frozen one-step velocity
 response are added to the archived fields in Python, for diagnostics.
 Result is gauge-free wall metrics, BF wall pressure/shear/traction at
 t=.4 only, normal-gradient/compatibility modes, extraction changes,
 dense wall maximum slip. No whole-domain BF velocity claim for response.
 Native residuals and mask consistency are verified in Fortran and Python.
 Strong wall compatibility is a necessary exact-no-slip identity;
 not the full assembled transient residual.

OPTIONAL FULL (do not submit until short/frozen results are reviewed):
 python3 Stage9Z/Stage9Z.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_9Z_FULL32 --full --cases P8_Z_SURFACE_C2 P8_Z_CORE_C2
 python3 Stage9Z/Stage9Z.py check --out ORIGINAL_PHYSALIS_9Z_FULL32
 bash Stage9Z/submit_Stage9Z.sh ORIGINAL_PHYSALIS_9Z_FULL32
Full = 40000 steps, t=.8, dt=2e-5, 32 MPI tasks, default account/QoS/
partition. No rerun of existing 9R baseline. Use only selected candidate(s).
Full results analyze/collect with the new root; same commands. BF at .4,
wall slip at .8, comparable to stored 9R. For large archives split the
already compressed tar.gz with split -b 100M -d -a 3; do not gzip twice.

VALIDATION STATUS:
 All generated inputs verified against their new manifests; original 9R
 166-file manifest verified. 4 short/diagnostic source object compilations
 and separate 32-core full candidate object compilations passed using
 actual archived includes. Final frozen Fortran object compiled; core
 hook compiled separately. Python frozen analysis schema/reconstruction
 tested using explicitly synthetic lift placeholders ONLY (no synthetic
 CFD results in package). Real archived field and extraction replay
 verified, original applied coefficient pressure targets verified.
 Complete MPI link/runtime of Stage9Z NOT performed here.
 9Y raw rank residuals independently recomputed. See verified audit JSON.
 This is a pressure-only controlled test, NOT the full joint optimization
 or global manufactured boundary-value solve previously proposed.
