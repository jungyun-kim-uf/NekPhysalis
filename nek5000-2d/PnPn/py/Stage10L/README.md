# Stage10L — global 32-rank cut-domain deferred momentum defect

## Scope
Research branch, not promoted production solver. L0 is immutable 9R control.
L1–L4 inject a deferred, masked weak operator difference into actual bfx/bfy
after pressure lift and before native pressure RHS projection. Existing native
pressure solver, velocity solver, time history, cage masks, Lamb feedback and
force definitions are retained. Physical continuity is not enforced exactly.
Do not call L3/L4 a monolithic physical stress solver.

## Run (five independent Job IDs, 32 ranks each)
From the existing research work directory, activate the Python environment
with numpy and scipy and extract this ZIP with `unzip -n`.

    bash Stage10L/submit_32.sh ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL ORIGINAL_PHYSALIS_10L_SHORT32_NEW 1000

Default is 1000 steps. All cases are cold starts; first 100 steps unchanged;
ramp = 1-0.99**(step-100) thereafter. No job array or data dependencies.
Five independent sbatch jobs, each one node, 32 MPI ranks, one CPU per rank.
The baseline source is verified before preparation. The default is site default
account/QOS/partition. Existing results are never overwritten.
The existing 9R build lock serializes shared tool compilation, NOT case time integration.

    cat ORIGINAL_PHYSALIS_10L_SHORT32_NEW/jobs.txt
    squeue -u "$USER"

After jobs finish (including failed jobs), run:

    python3 Stage10L/audit_L.py --root ORIGINAL_PHYSALIS_10L_SHORT32_NEW
    tar -czf NEKPHYSALIS_STAGE10L_SHORT_RESULTS.tar.gz --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' ORIGINAL_PHYSALIS_10L_SHORT32_NEW

Check each QH_COMPLETE, qh_runtime.log, slurm_*.err, SL_DEFECT_HISTORY.dat
and stage10l_analysis/stage10l_audit.json. Incomplete runs must not be promoted.
The audit uses raw SEM checkpoints and matched L0 comparison; BF only at t=.4.
A short run ends at t=.02 and is not comparable to mature BF data.
Use 40000 instead of 1000 with a NEW output root only after short-run validation.
Do not submit both groups concurrently (max 5 cases).

## Five formulations
- L0_CONTROL: unchanged 9R momentum/pressure equations.
- L1_SPATIAL: physical-cut viscous and pressure gradient weak operators plus
  analytical wall normal viscous derivative; original mass/history.
- L2_MASS: L1 plus consistent cut-domain mass and actual BDF/AB load quadrature.
- L3_STRESS: L2 plus physical grad-div term (stress-divergence volume identity).
- L4_TRACTION: L3 plus analytical wall pressure traction relative to the
  current numerical pressure trace, with actual cage-lift gauge.
  This is not a complete independent symmetric-stress traction discretization.

The implementation is deferred: native momentum and pressure operators remain
unchanged, and the operator difference is evaluated on extrapolated velocity
with current constrained values and lifted pressure. Native bfx/bfy are the
same corrected loads in both native solves. No independent wall velocity
constraint or post-solve field overwrite. No BF fitting. Pressure continuity
projection still uses native operators, so no claim of exact physical
continuity or p-convergence.

The hook stops visibly if max local |dt*delta_force/bm1| exceeds 0.1 m/s,
rather than clipping. This is a provisional safety limit, not a proven
stability criterion. Fixed P8, stationary centered sphere only; validates
element IDs, node coordinates, radius, viscosity, density and local mass.
Q48 cut quadrature. Q64 preparation also supported with prepare_L.py.
No new .rea/.par keys; only numSteps/writeInterval change for short mode.

## Validation
- Supplied 10K archive reviewed: 5 jobs, 2 windows each, local evolution only.
- Continuous exact Stokes weak identity checked on both cut elements, interior
  test functions; gauge consistency verified. See mature_preflight_Q48.json.
- Actual mature 9R predictor/BDF/AB capture used in local one-step response.
  This is NOT a Stage10L actual CFD outcome. No pressure or slip success claimed.
- Short input preparation with archived 9R data verified (5 fresh cases).
- The added hook and patched PLAN4 compiled as objects with local gfortran and
  archived headers. No MPI link or execution here.
- The raw-checkpoint and patch wall evaluators reproduce archived 9R at t=.4.
- Local calculations used available container resources, not 32 MPI ranks.
- Actual HPC time integration, stability, full-run improvement and p-convergence
  remain unverified. Only run the new global short cases to test them.
