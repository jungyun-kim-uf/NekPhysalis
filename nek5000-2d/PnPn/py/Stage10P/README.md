# Stage10P — geometry-gated Original Physalis matching

Experimental global CFD, not a new production solver. Preserve the verified 9R PLAN4,
Lamb HN5, scalar-product extraction, DIV_TARGET map objective, force definition and
uniform 160×40 mesh. No wall trace constraint, BF forcing, or field overwrite.
The BF model calculation is an independent diagnostic, never an input to CFD.

| Job | order | q/a | CPUs |
|---|---:|---:|---:|
| P0_MODEL_Q106 | BF extraction diagnostic | 1.06 | 32 |
| P10_NEAR | 10 | 1.06 | 32 |
| P16_NEAR | 16 | 1.06 | 32 |
| P20_NEAR | 20 | 1.05 | 32 |
| P20_FAR_CONTROL | 20 | 1.14 | 32 |

The P20 pair isolates radius at the same resolution, dt, beta and quadrature.
P10/P16 share q. This is not yet a fixed-q p-convergence study.
Require positive cage separation >= 0.15 mean nodal spacing in preflight and runtime.
All CFD cases use dt=5e-6 s, beta=1-0.99**0.25, QE32 (192 samples),
and keep CV diagnostic radius at 1.14. Default 80000 steps matches BF t=0.4.
P20 memory, stability and time-to-solution are not established.

## Submit from the HPC run directory
```bash
sha256sum -c Stage10P_SHA256.txt
unzip -n Stage10P.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
BF=/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24/set0.f00004
bash Stage10P/submit_32.sh "$BASE" "$BF" ORIGINAL_PHYSALIS_10P_MATCH32_NEW
```
Requires numpy, scipy, threadpoolctl and the original working Nek5000 build environment.
Optional last argument `1000` with a different new output root for a smoke test;
no BF comparison at its endpoint. Do not launch both sets concurrently.
Five independent jobs, no array, no dependency, one node each, 32 CPUs each.
Do not submit while other research jobs would push concurrent usage over five cases.
Input preparation uses one BLAS thread on login. All scheduled numerical analysis
jobs request 32 CPUs. Existing input and result directories are not overwritten.
If submission fails partway, inspect jobs.txt and squeue before taking action.

## After all jobs finish
```bash
cat ORIGINAL_PHYSALIS_10P_MATCH32_NEW/jobs.txt
find ORIGINAL_PHYSALIS_10P_MATCH32_NEW -name QH_COMPLETE -print -exec cat {} \;
bash Stage10P/submit_audit_32.sh ORIGINAL_PHYSALIS_10P_MATCH32_NEW
```
After the audit job finishes:
```bash
tar -czf NEKPHYSALIS_STAGE10P_RESULTS.tar.gz --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' ORIGINAL_PHYSALIS_10P_MATCH32_NEW
gzip -t NEKPHYSALIS_STAGE10P_RESULTS.tar.gz
```
Preserve failures and logs. Audit compares raw field to matched BF and reports
physical errors, coefficient recurrence and quadrature replay, geometry and P20 pair.
Do not promote on algebraic residual alone.

## Validation limitations
Actual verified 9R input generation at 1000 and 80000 steps, 166 manifest
entries per case; four modified set.usr object compilations (smoke decks,
gfortran, temporary PARALLEL.default stand-in). Native MPI linking/run,
P20 resource demand, actual BF q=1.06 evaluation and new CFD convergence
remain untested. Frozen target diagnostics are not CFD predictions.
Legacy array-bound warning remains in source. No new `.rea` or `.par` keys.
