# Stage10Q — fixed P8 coupled analytical pressure/velocity cage experiment
## Purpose
Do not repeat the previous p tests. Keep original 9R PNPN P8/P8 HN5 QE16,
q/a=1.14, dt=2e-5 s, beta=.01, uniform 160x40 mesh. Baseline immutable.
Q1 adds **Lamb pressure** on existing exterior velocity-cage nodes, not
new velocity nodes. Original interior pressure set anchors the pressure
gauge. Patch `sm_lift_begin` before the pressure residual/HSOLVE. No change
to private PLAN4, time history, scalar-product extraction, force, or
post-solve fields. Pressure pin replaces pressure PDE rows; this is an
experimental hard analytical pressure boundary treatment, NOT proven
compatible, and can degrade continuity and feedback.

## Main HPC run
Upload ZIP and checksum in the work root. `sha256sum -c Stage10Q_SHA256.txt`
then `unzip -n Stage10Q.zip`.
```
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
python3 -c 'import numpy, scipy, threadpoolctl'
bash Stage10Q/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10Q_SUITE32_NEW 1000 suite
cat ORIGINAL_PHYSALIS_10Q_SUITE32_NEW/jobs.txt
squeue -u "$USER" -o "%.18i %.24j %.8T %.6C %.10M %R"
```
Run only one suite at a time; ensure no other jobs make total >5 research
cases/160 cores. Each job 32 MPI ranks, one node, default account/QOS/
partition, no dependency or array. Generation is checked against the
archived 9R manifest and actual BF reference NPZ. No BF binary needed.
All actual cases start from original 9R initial conditions (no restart).
Q0_CONTROL: actual original 9R, 1000 steps.
Q1_COLOCATED: same plus outer pressure cage.
Q3_MMS_BASE: independent steady forced Navier–Stokes field, original cage.
Q4_MMS_PAIRED: same independent forcing plus paired pressure cage.
Q5_MMS_CONSISTENT: Q4 plus exact regular interior target extension.
MMS is a diagnostic only: committed analytical coefficients intentionally
fixed to the known classical n=1 Stokes solution, raw extraction still
recorded; not a production feedback algorithm. Initial field from exact
continuum solution. Forcing from analytical derivatives, not discrete
operator times target. Smooth regular interior, exact Lamb between 1a and
5a, C3 radial transition to uniform field at 6a. The interior extension
is fictitious and the manufactured forcing is not the actual Re100
physical problem. Wall spatial compatibility formula remains useful for
actual cases, but unforced spatial NS residual in MMS is not PDE error.
Use exact reference error and raw actual-field surface/volume errors.

## Postprocess after all jobs have ended
```
bash Stage10Q/submit_audit_32.sh ORIGINAL_PHYSALIS_10Q_SUITE32_NEW
```
Audit job uses 32 CPUs, 1 process; independent ID. `stage10q_analysis_*/report.json`
has full results and any per-case error. It evaluates actual FP64 fields,
not imposed values; original 400 pressure test rows including the 23 newly
pinned rows via verified local native reconstruction. D=OPDIV, G=CDTP,
units 1/s. These are offline patch norms, not live global residuals.
BF comparison only at t=.4. MMS volume reference uses independent exact
field, no BF optimization. `valid_completed_run` means run and audit
completed, NOT physical acceptance. If audit fails preserve raw logs.
```
tar -czf NEKPHYSALIS_STAGE10Q_SUITE_RESULTS.tar.gz \
    --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' \
    ORIGINAL_PHYSALIS_10Q_SUITE32_NEW
gzip -t NEKPHYSALIS_STAGE10Q_SUITE_RESULTS.tar.gz
```
Do not delete failed runs, existing directories or retry blindly.

## Additional modes — NOT automatic; decide after suite
`short` = only Q0,Q1. `mms` = only Q3–Q5. Same 1000 steps by default.
`matched` = Q1 only at 20000 steps (.4 s) or 40000 (.8 s). Compare against
existing 9R instead of rerunning baseline. `pulse` = Q2_DELAYED_PAIRED only
20400 steps, activating paired pressure at 20001 after actual 9R
mature-time trajectory. This is a delayed persistent switch, not the
rejected pressure relocation. Use distinct new directories for all.
```
bash Stage10Q/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10Q_MATCH32_NEW 20000 matched
```
Do not run matched or pulse until short actual run and MMS indicate a
reason to do so. No automatic promotion. Required metrics: Un/Ut RMS
<=1e-4 m/s, sampled maxima <=1e-3, BF exterior <=0.1%, near-wall <=0.5%,
pressure and traction <=1%, physical strong divergence, common-row
continuity, wall momentum, actual feedback stability, later p-convergence
and cost. Local fixed-history preflight has both improvements and
regressions. It is not a successful CFD result.

## Local evidence
`preflight_Q.json`: actual 10D/10J native P8 fixed-history response at
steps 20000 and 40000. Compare original, added paired pressure and rejected
relocation. Same original pressure test rows used for comparisons.
`local_preflight/preflight_Q.py`: reproduction, needs actual Stage10D and
Stage10J/full/P8_G_VECTOR_40000 paths and stored BF NPZ. All Python code
and local results are separate from the HPC case generator.
`validation/validation.json`: manufactured analytical/FD check, Fortran
object compile (temporary parallel include; not MPI), input generation,
archived 9R full audit. Original 9R binary file hash provenance checked by
generator. `native_common_rows_Q.npz`: patch reconstruction from actual
10D geometry/masks. Actual new CFD linking/runtime not tested locally.
Existing legacy Fortran array-bound warning remains. Do not interpret
object compilation as MPI success.
