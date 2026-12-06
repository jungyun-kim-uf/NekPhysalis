# Stage10O phase 1 — model, frozen target, directional global feedback

This is a gated research experiment, NOT a production solver. Five independent
Slurm jobs, each 32 allocated cores, with distinct job IDs; no array/dependencies.
Do not run alongside other cases if that would exceed five concurrent jobs.
O1/O2a are Python analysis jobs (1 task x 32 CPUs); O3 uses 32 MPI ranks.
No account/QOS/partition specified. Existing cases are read-only.

## Usage
```
bash Stage10O/submit_32.sh VERIFIED_9R_ROOT BF_P24_XUP NEW_ROOT
```
Default 20400 CFD steps with one pulse at 20000 (t=0.4 s), ends at 0.408 s.
Optional final two arguments: STEPS PULSE_STEP (steps divisible by 4).
Requires exact archived 9R input manifest, checksums and checkpoints, BF NPZ,
and raw single-file P24 XUP at t=0.4. If the original 9R directory was lost,
use the restored STAGE9R_VERIFIED_SOURCE root. Do not recreate manifests.
Python dependencies: numpy scipy threadpoolctl.

O1: independent BF field scalar-product extraction at radii 1.05,1.10,1.14,1.20,
Q16/32/64 per split angular interval; same formulas, HN5, no BF fitting.
Checks geometry and wall agreement with archived reference. BF data are never
used as CFD forcing. Raw BF format must match the existing reader. No silent
extrapolation. Surface errors use gauge-free pressure, shear and vector traction;
near-wall region uses common archived volume samples.

O2a: exact 9R ghost map plus harmonic pressure continuation evaluated as a
hypothetical complete analytical target, compared to actual checkpoints and
Lamb solution. All exterior nodes are set analytically in this hypothetical
target, even free nodes; this is an algebraic difference decomposition, not
a causal PDE error decomposition. Not a new manufactured CFD.

O3 control/plus/minus: one diagnostic perturbation along committed coefficient
vector, relative +/-1e-4 after relaxation and before history logging at step
20000. No velocity or pressure overwrite, original private PLAN4 and native
history unchanged. Control has zero pulse. This is a directional impulse
response of the actual time-dependent system, not the full 10x10 Jacobian.
A cold start is required to preserve native history; baseline is not restarted.
The three trajectories need identical input, dt, and rank count. Ordinary
recurrence checks must be adjusted for the deliberate pulse, as in audit_O.py.
No BF coefficient is used in CFD. O3 is diagnostic, not a new physical solution.

## After all jobs complete
```
python3 Stage10O/audit_O.py --root NEW_ROOT --out NEW_ROOT/O3_audit_$(date +%Y%m%d_%H%M%S)
tar -czf NEKPHYSALIS_STAGE10O_RESULTS.tar.gz --exclude=.nek_qh --exclude=obj --exclude=nek5000 NEW_ROOT
gzip -t NEKPHYSALIS_STAGE10O_RESULTS.tar.gz
```
O1/O2a write reports automatically. If any case fails, preserve logs and archive
without rerunning. O3 audit requires all three successful runs.
O4 exact lifting equivalence and O5 inner coupling NOT implemented; decide after
O1/O2a/O3, no claim of full global manufactured transmission or full Jacobian.

Validation: O1 synthetic extraction and original QE16 regression passed. O2a
actual 9R checkpoints evaluated. O3 3x166 manifest files verified; O3_PLUS
set.usr compiled to object using local gfortran, legacy warning preserved.
No raw BF binary available locally, no MPI linking/runtime, no HPC submission.
