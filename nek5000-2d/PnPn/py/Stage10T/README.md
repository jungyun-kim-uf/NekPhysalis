# Stage10T — actual Re100 multi-shell radial matching
Experimental: not a production promotion. Do not repeat the Stage10R/S
manufactured HN5 problem or a p-sweep. All runs are P8/P8 on the verified 9R
uniform background mesh with Original Lamb HN5, original cage, native
PLAN4, original force routine, dt=2e-5, beta=.01, QE16 per sphere.

## Hypothesis and constraints
Each shell coefficient is computed from the original pressure and tangential
velocity scalar products on the actual numerical field. For a smooth fixed
no-slip near-wall solution, an analytical model matching wall pressure and
shear matches the first pressure derivative and the first two tangential
velocity derivatives through the wall momentum identities. A leading
quadratic radial coefficient bias is a plausible local asymptotic model,
not a proven model for a finite shell distance or an inaccurate SEM field.
Fit c(q)=c0+b*(q-1)^2, using only q>=1.14, and use its intercept as the raw
coefficient in the existing beta-relaxed update.
T1 uses 1.14,1.20; T2 uses 1.14,1.16,1.18,1.20. Weights are fixed from
geometry and this model alone, NOT fitted to BF. All outer shell values
come from actual native GLL/GLJ interpolation. Each extra radius has its
own cloned native sampler cache. Negative weights can amplify errors.
This modifies the coefficient estimator, not the original single-shell
scalar-product formula, Lamb basis, cage geometry, hydrodynamic force,
pressure/momentum solver or BDF/AB history. No artificial physical forcing,
new hard pressure pins, independent wall constraint or post-solve overwrite.
Do not label this as unmodified Original Physalis single-shell extraction.

## Case design
Two independent 32-rank cases, not five by default. Reuse archived 9R as
control. Default 20000 steps, activation at step 18000, final t=.4 (matched
BF). Both cold starts follow archived 9R before activation, rather than
restart from an XUP file that does not preserve all time/Physalis history.
The unmodified initial integration is necessary for the valid history;
no separate baseline CFD rerun. Smoke optionally 1000 steps, activation 500.
Do not treat smoke as matched-time BF or full accuracy. Independent job IDs,
no job array/dependencies, one node each, default account/QOS/partition.
Two jobs use 64 cores total. Do not exceed five simultaneous jobs overall.

## Run
```bash
sha256sum -c Stage10T_SHA256.txt
unzip -n Stage10T.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
python3 -c 'import numpy, scipy, threadpoolctl'
bash Stage10T/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10T_MATCH32_NEW
cat ORIGINAL_PHYSALIS_10T_MATCH32_NEW/jobs.txt
squeue -u "$USER" -o "%.18i %.26j %.8T %.6C %.10M %R"
```
Optional smoke first (do not submit smoke and matched simultaneously):
```bash
bash Stage10T/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10T_SMOKE32_NEW 1000 500
```
Never overwrite old directories. All source inputs, checkpoints and actual
coefficient history are checked against archived hashes. If the baseline
path is not present, locate the verified 9R directory; do not skip checks.

After the two jobs finish:
```bash
find ORIGINAL_PHYSALIS_10T_MATCH32_NEW -name QH_COMPLETE -print -exec cat {} \;
bash Stage10T/submit_audit_32.sh ORIGINAL_PHYSALIS_10T_MATCH32_NEW
```
After audit finishes:
```bash
tar -czf NEKPHYSALIS_STAGE10T_RESULTS.tar.gz \
 --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' \
 ORIGINAL_PHYSALIS_10T_MATCH32_NEW
gzip -t NEKPHYSALIS_STAGE10T_RESULTS.tar.gz
```
For smoke substitute its root and use a different archive name. Preserve
failed jobs and logs; do not delete/retry blindly.

## Diagnostics
ne_samples_qe16.dat remains original shell sample. ne_coeff_history.dat
raw columns are original q=1.14 before activation, combined raw afterward.
tt_shell_coeff.dat contains every original per-shell coefficient for all
active steps; tt_shell_samples.dat contains additional sample vectors at
every 100 steps. audit_T.py replays all, tests recurrence and pre-activation
trajectory against verified 9R, and evaluates actual raw SEM fields at all
saved checkpoints. BF compares only at exact t=.4. Include native common
400-row OPDIV/CDTP (reconstructed), physical divergence, wall momentum
compatibility, dense maxima, pressure, traction, force and raw BF errors.
The frozen estimator may improve Lamb pressure without improving actual
SEM pressure or slip. Do not promote on that basis.

## Local tests and limitations
validation/T_preflight.json is a real offline analysis of verified 9R t=.4/.8,
not a new CFD calculation. `preflight_T.py --baseline "$BASE" --out <new.json>`
reproduces it (32 CPU allowance; use compute node for analysis).
Validation contains S actual reports, R1 comparison, O1 independent BF
report, actual 9R raw reference metrics, scalar Python–Fortran test, source
generation/hash checks, object compilation, synthetic audit-parser fixture,
mock Slurm calls. Actual MPI linking, rank cache initialization, actual
Stage10T dynamic stability and full CFD not yet verified. Direct feed-through
linearization fixes free nodes and pressure gauge; not the full coupled
Jacobian. Negative extrapolation weights and higher-order radial terms
may invalidate the approximation. Local compilation used temporary
PARALLEL include; inherited legacy array-bound warning remains.
Original 9R remains production baseline.
