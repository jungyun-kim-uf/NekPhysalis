# Stage10V — paired finite-Re particular-field actual CFD
Experimental; baseline remains 9R. No new pressure pins, body forcing, independent wall constraint, polynomial order change, or post-solve field overwrite.

## Purpose and limitations
Stage10U verified a forced spherical Stokes radial system against original BF P24 t=0.4 binary. V uses that system with actual numerical material acceleration, but the raw SEM accuracy is NOT yet demonstrated. All runtime tables were built from verified 9R geometry and t=0.4 field only. The BF NPZ is copied solely for postprocessing. The homogeneous Lamb coefficients still come from original scalar products of the actual pressure and tangential velocity after subtracting the raw particular solution at q=1.14a. This is an extension of original Physalis, not unchanged single-shell Physalis.
- V1_FROZEN_PAIR: frozen acceleration from 9R t=0.4, actual live homogeneous coefficient, paired particular targets. Diagnostic only, no production promotion.
- V2_LIVE_CONVECTION: live pointwise native-polynomial convection at every step. The temporal term is recorded but not used in correction.
- V3_LIVE_BDF2: live convection plus BDF2 derivative of same-phase actual velocity samples, obtained at two previous time steps. This is not the native AB/dealiased assembled forcing.
- All modes use same original 9R dt=2e-5, beta=.01, HN5, QE16, P8, 6400 elements, 32 MPI ranks, unchanged private PLAN4. Both homogeneous coefficients and particular target vector use the same beta and update phase.
- Particular field wall state (U,V,W,P)=0; zero continuation inside the sphere. Existing pressure cage and pressure core are interior, so no nonzero particular pressure is injected there. Their homogeneous pressure values change through the corrected coefficients. The existing ghost map is unchanged and driven by the corrected homogeneous coefficients. This may still limit accuracy; no claim of globally regular discrete lifting. The spherical n=0 pressure mode and modes n>5 are not included in the correction.
- Fixed-sphere/affine P8 only. No restart, arbitrary mesh, moving-particle or 3D support.
- Runtime guard verifies 3104 sample owners, exact pre-activation coefficient state, time-step phase, 36 cage local copies, finite particular field, and catastrophic amplification (0.5 m/s cage component or 1e3 nondimensional state; not tuned acceptance criteria). If a guard aborts, retain logs, do not rerun blindly.

## Run from the original research work directory
```bash
sha256sum -c Stage10V_SHA256.txt
unzip -n Stage10V.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
python3 -c 'import numpy, scipy, threadpoolctl'
bash Stage10V/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10V_PAIR32_NEW
```
Default: 3 independent jobs, 32 MPI ranks each, 96 cores total. No array/dependency, default Slurm account/QOS/partition. Ensure other running jobs plus these do not exceed 160 cores.
All start from initial condition; before step 18000 original 9R dynamics are preserved, two history samples collected at 17998/17999. Activate at step 18000; stop at 20000, t=.4 s. No extra baseline full run. 2000 active coefficient updates plus activation step itself.
Optional single candidate: append `frozen`, `live`, or `bdf` after NEW_ROOT.
Optional smoke: `bash Stage10V/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10V_SMOKE32_NEW all 1000 500`. Smoke cannot establish matched-time BF accuracy, and the frozen source is not matched to smoke time. Use distinct directories; do not submit smoke and default simultaneously.
Do not delete or overwrite existing directories.

## After all CFD jobs finish (including failed jobs)
```bash
cat ORIGINAL_PHYSALIS_10V_PAIR32_NEW/jobs.txt
find ORIGINAL_PHYSALIS_10V_PAIR32_NEW -name QH_COMPLETE -print -exec cat {} \;
bash Stage10V/submit_audit_32.sh ORIGINAL_PHYSALIS_10V_PAIR32_NEW
```
Audit is another independent 32-core allocation (1 task, 32 CPUs); wait for CFD jobs to finish before audit. It checks original coefficient recurrence and corrected shell replay, particular relaxation and modal-force replay, raw SEM surface/traction/volume/divergence and original common-row OPDIV/CDTP reconstruction. BF evaluation only at t=.4. An improvement in analytical model is not enough. The conservative directional screen requires pressure and traction improvement and no worsening of compared physical metrics, CFL <=0.5, live mode; absolute goals separately reported. No candidate is automatically promoted. Failed cases produce error reports, not false success. The finite sample maxima are not certified mathematical maxima.

After audit completion:
```bash
tar -czf NEKPHYSALIS_STAGE10V_RESULTS.tar.gz \
  --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' \
  ORIGINAL_PHYSALIS_10V_PAIR32_NEW
gzip -t NEKPHYSALIS_STAGE10V_RESULTS.tar.gz
ls -lh NEKPHYSALIS_STAGE10V_RESULTS.tar.gz
```
Upload archive even if a case fails. Do not promote V1 frozen. If V1 improves but live branches fail, investigate acceleration feedback and temporal consistency; if all fail without implementation errors, investigate representation/transmission of composite targets before further new estimators. If live raw physical metrics improve, review time histories and then perform a longer physical-time/efficiency check.

## Local evidence
See `validation/validation_summary.json`, `validation/transfer.json`, `validation/U0_BF_binary_report.json`. Python/Fortran native interpolation and BDF2 sample derivatives were verified using actual 9R local field with serial stubs (quadratic-in-time scaling for temporal derivative); object compilation passed for three branches using a temporary PARALLEL include. This is not MPI linking/runtime verification. Archived legacy array-bound warning remains. `build_V.py` reconstructs the transfer map from a verified 9R case directory (use existing `verify_base` provenance before regeneration). The included tables are already built and hashes enforced; no rebuilding necessary.
