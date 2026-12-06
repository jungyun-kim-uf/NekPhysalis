# Stage10R — actual global HN5 manufactured transmission and feedback

This is a diagnostic suite, not a new production Re100 solver.
Keep verified 9R as baseline. Q1 exterior hard pressure pins are rejected.
No p sweep, no new pressure rows, no RHS masking, no independent numerical wall constraint.

## Cases
All P8/P8, 160 x 40 elements, HN5 extraction, QE16, q/a=1.14,
dt=1e-5 s, beta=1-sqrt(.99), default 2000 steps (t=.02 s).
R0 uses actual 9R step-20000 n=1 coefficients, truncates n=2..5
in exact solution and prescribed target; native raw extraction still HN5.
R1 uses all ten actual 9R step-20000 coefficients, frozen targets.
R2 same exact reference as R1, seed committed vector at step zero,
then normal scalar-product extraction and beta update.
R3 same as R1 but exact regular coefficient-dependent interior target,
retaining original pressure mask; no Q1 exterior pins.
R4 same as R3 with live feedback as in R2.
The independent continuous body force/initial field is fixed in each case.
R3/R4 interior targets use CURRENT committed coefficients, not the fixed
forcing coefficient vector. Every case is forced NS, not physical unforced Re100.

## Exact continuum reference
The axisymmetric streamfunction and solid harmonics reproduce Original Lamb
on 1 <= R/a <= 1.45; the taper is beyond sqrt(2)*a (the corner of the two
cut elements). A Taylor radial continuation in t=(R/a)^2 matches derivatives
through order 3 for streamfunction and order 2 for pressure at t=1.
Smooth C3 cutoff in t from 1.45a to 2a and uniform flow outside.
The fictitious interior and cutoff can have large velocity/forcing;
they are diagnostic constructions, not new production physics.
Use the independent exact acceleration (u.grad)u + grad(p)/rho - nu lap(u)
through userf; rho=1. Never use BF as a forcing or fitting target.
The timestep was halved to limit CFL for manufactured fields with higher speeds.
A fixed reference field with live feedback measures a dynamic consistency
test, not a fully coupled production model or global stability proof.

## Run
In the usual HPC work root:
```
sha256sum -c Stage10R_SHA256.txt
unzip -n Stage10R.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
python3 -c 'import numpy, scipy, threadpoolctl'
bash Stage10R/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10R_MMS32_NEW 2000
cat ORIGINAL_PHYSALIS_10R_MMS32_NEW/jobs.txt
squeue -u "$USER" -o "%.18i %.24j %.8T %.6C %.10M %R"
```
Submit only when there is capacity for 5 independent 32-rank jobs
(160 cores total including other research jobs). One node per case,
32 tasks, 1 CPU per task; no arrays/dependencies/account/QOS/partition.
Existing directories are refused. The generator verifies original 9R
manifest, checkpoints, BF reference NPZ, and actual coefficient history hash.
BF NPZ provides angular quadrature only; no matched BF comparison at t=.02.
Permitted explicit step counts: 100, 500, 1000, 2000, 4000.
Use 2000 by default; outputs at steps 500,1000,1500,2000.
If a job fails, retain logs and outputs; do not rerun without diagnosis.

After ALL CFD jobs finish:
```
bash Stage10R/submit_audit_32.sh ORIGINAL_PHYSALIS_10R_MMS32_NEW
```
This is one separate 32-CPU Python analysis job, not MPI. Wait for it to
finish before archiving; report.json lives in stage10r_analysis_TIMESTAMP.
If audit job fails, keep logs (the actual binary files can be reanalyzed).
```
tar -czf NEKPHYSALIS_STAGE10R_RESULTS.tar.gz \
    --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' \
    ORIGINAL_PHYSALIS_10R_MMS32_NEW
gzip -t NEKPHYSALIS_STAGE10R_RESULTS.tar.gz
```
Upload the archive, including failed cases/logs if any.

## Interpretation
- R0/R1: full harmonic content sensitivity at same P8, timestep and matching
  geometry. The exterior/inner reference fields also change with harmonics;
  this is not a proof of causal isolation of an individual harmonic.
- R1/R2: fixed vs live coefficient feedback under identical exact continuum
  initial field/forcing and standard cage.
- R1/R3 and R2/R4: regular inner transmission without hard pressure pins.
- Compare ideal nodal interpolant and actual raw numerical checkpoints.
  Ideal interpolant uses exact continuum sampled on native GLL/GLJ nodes,
  not actual cage and not a lower bound on error.
- Separate physical 1..1.14 and 1.14..1.45 regions from artificial cutoff
  and uniform far-field region. Pressure gauge is removed separately per region
  (offset is also reported), and traction is compared against fixed reference.
- Same original 400 native test rows reconstructed from 10D; the former
  Q 23-row subset is not pinned in R.
- Compare physical no-slip and stress, not imposed target values or algebraic
  residual alone. Fixed manufactured reference pressure/traction goals 1%,
  surface RMS <=1e-4, dense sampled maxima <=1e-3, near-wall relative velocity
  <=.005. Do not promote manufactured results to actual unforced Re100 success.
  No BF comparison or p-convergence/cost certification is possible here.
- If R1 already fails, inspect ideal representation versus PDE response and
  monitor cutoff/inner contamination. If fixed passes but live fails, inspect
  actual extraction map. If R3 improves over R1 and R4 over R2 without degrading
  continuity, consider that coefficient-dependent inner map for a production
  comparison only after checking its behavior with actual unforced Re100.
  If both fixed/live pass yet Re100 is poor, investigate finite-Re model
  discrepancy independently (Stage10O evidence), not higher P or hard pins.

## Validation and limitations
validation/Q_actual_review.json: actual Q archive reanalysis (all 830 input
manifest entries verified in archive; final raw field diagnostics).
validation/R_preflight.json: independent continuum finite-difference checks,
Python/Fortran comparisons, scalar-product recovery, ideal interpolation
calculated on actual geometry, 5 generated input manifests, 5 object compiles,
mock independent Slurm submission. Actual R MPI linking/runtime not tested.
Local compilation used temporary PARALLEL include; legacy array bounds warning
at stage12_lagrange_1d remains. Source modifications are based on archived
private 9R core and preserve PLAN4 hash. No production modification proven.
