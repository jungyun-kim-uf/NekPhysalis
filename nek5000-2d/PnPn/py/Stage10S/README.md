# Stage10S — independent continuum load and cage-factorial verification
**Not a production NekPhysalis solver. No new physical Re100 forcing.**

## Why
R1 fixed HN5 failed despite a correct analytical coefficient. Its manufactured cutoff
was also inaccurate outside the cage. In actual archived R1 PLAN4, makeuf calls
NEKUF and multiplies the nodal userf acceleration by BM1. Independent split
quadrature of the same continuum source gives a 42.1147% relative Euclidean
difference between element-local nodal and integrated weak load vectors.
This does not prove that load quadrature explains all R1 errors.

The exact same R1 continuum field, initial condition, fixed HN5 coefficient,
P8/P8, dt=1e-5, 2000 steps and native discretization are retained, with the
following diagnostic exceptions:

| Case | velocity cage | pressure cage | MMS load |
|---|---|---|---|
| archived R1 (reuse, no new job) | yes | yes | nodal |
| S0_FREE_NODAL | no | no | nodal |
| S1_U_ONLY_NODAL | yes | no | nodal |
| S2_P_ONLY_NODAL | no | yes | nodal |
| S3_BOTH_WEAK_LOAD | yes | yes | integrated |
| S4_FREE_WEAK_LOAD | no | no | integrated |

Free cases bypass only internal cage injection and corresponding validation calls.
Legacy Physalis bookkeeping/geometry/extraction is still active; not a pristine
upstream Nek run and not a physically valid production particle solver.
All coefficients remain fixed in these diagnostic cases; raw extraction is recorded.
No direct forcing or cage-free method is proposed for production.

The integrated load is integral of the *continuous* acceleration times local test
basis and r dz dr, split at s/a=1, 1.45, 2. GL32-vs-GL64 relative discrepancy
2.499e-10. Eight affected global elements. `ss_projected_load.f` returns the
weak load divided by native local BM1 so that the existing `makeuf` multiplication
reconstructs the integrated load. Runtime BM1 must match independently integrated
mass to relative 1e-8 or terminate. No changes to `makeuf`, convection, BDF/AB,
or pressure operator itself, except omission of the internal pressure-lift calls
in diagnostic no-pressure cases. Native BM1 runtime and MPI linking not yet tested.

All cases use explicit native coordinates in userf, rather than relying on NEKUSE x,y.
A warning is recorded once per rank if the old and explicit coordinates differ;
if any warning is present, R1 comparisons with new nodal cases are confounded,
and a matched both-cage nodal control is required before attributing differences
solely to constraint changes. No automatic rerun. Final independent quadrature
milestone now added at step 2000. `audit_S.py` can also audit Stage10R without
mislabeling the last available independent quadrature as final.

## Run (32 MPI ranks each; five independent IDs)
From the usual working directory:
```bash
sha256sum -c Stage10S_SHA256.txt
unzip -n Stage10S.zip
python3 -c 'import numpy, scipy, threadpoolctl'
RROOT="$PWD/ORIGINAL_PHYSALIS_10R_MMS32_NEW"
bash Stage10S/submit_32.sh "$RROOT" ORIGINAL_PHYSALIS_10S_LOAD32_NEW
cat ORIGINAL_PHYSALIS_10S_LOAD32_NEW/jobs.txt
squeue -u "$USER" -o "%.18i %.26j %.8T %.6C %.10M %R"
```
The completed R1 inputs and final checkpoint must match the archived SHA256.
No baseline recalculation, no restart, no overwrite. Five single-node 32-rank
jobs (not arrays); no specified account/QOS/partition, no dependencies.
After the jobs are finished:
```bash
find ORIGINAL_PHYSALIS_10S_LOAD32_NEW -name QH_COMPLETE -print -exec cat {} \\;
bash Stage10S/submit_audit_32.sh ORIGINAL_PHYSALIS_10S_LOAD32_NEW
```
After the audit job finishes:
```bash
tar -czf NEKPHYSALIS_STAGE10S_RESULTS.tar.gz \\
  --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' \\
  ORIGINAL_PHYSALIS_10S_LOAD32_NEW
gzip -t NEKPHYSALIS_STAGE10S_RESULTS.tar.gz
```
Keep any failures and logs. No automatic full run.

## Reproduction
`build_load_S.py --field <R1_HN5_FIXED/set0.f00004> --out <new-directory>`
regenerates the split quadrature arrays and Fortran table. Do not overwrite the
provided inputs. Use on a compute node (32 cores). The included load_S.npz
and validation files contain the actual local results. `audit_S.py` is also
compatible with the existing completed R suite.

Local verification: all 830 R inputs, all 20 R checkpoints, independent force
integration, five new 166-input case generations, Python/Bash syntax, five usr
objects and modified private core objects, mock five sbatch calls.
Actual Stage10S CFD, MPI link/runtime and native BM1 checks are not verified.
A temporary PARALLEL include was used for object compilation; inherited legacy
array-bound and COMMON size warnings remain. No production promotion.

## Decision
S0 vs archived R1 isolates both cages jointly (subject to coordinate check).
S1/S2 distinguish U/P constraint contributions. S3 vs R1 and S4 vs S0 test
load quadrature with and without constraints. S3 vs S4 tests remaining cage
effect with integrated load. No fully crossed U-only/P-only weak-load factorial.
If unconstrained solutions remain inaccurate, fix the MMS reference/cutoff and
global native discretization validation before blaming Physalis or doing more
production changes. If cage-free is accurate but both-cage is not, isolate
the corresponding cage condition and redesign that coupling without violating
the Original Physalis requirements. Production baseline remains 9R.
