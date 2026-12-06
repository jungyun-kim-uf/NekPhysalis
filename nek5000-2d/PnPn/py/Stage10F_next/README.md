# Stage10F — actual-RHS paired analytical spatial-defect screening

Status: executed locally against real archived Stage10B and Stage10D data.
This package is a frozen local response study, NOT a production Nek5000 patch,
NOT a transient CFD run and NOT a demonstrated solution of the research problem.
Production baseline remains 9R. No original files are modified.

## New entry points

- Stage10F.py: four formulations, actual pressure RHS reconstruction, paired force
  response, native and physical continuity metrics, frozen coefficient response,
  held-out BF surface comparisons at t=0.4 only.
- run_local.sh: execute all four cases concurrently, with one BLAS thread per
  local process. Output directory must not exist.
- Stage10F.slurm: optional 32-CPU allocation per case, array 0-3%4.
  This is one Python process per case with BLAS limited to 32 threads, NOT 32
  MPI CFD ranks. No partition/account/QOS. Not submitted or tested on HPC.
- validation/ and validation_q64/: local actual-input outputs, q48 and q64
  physical quadrature. Each case has report.json and two field NPZs.
- quadrature_comparison.json: comparisons of q48/q64 output.
- E5_map.npz: unchanged per-unit E5 candidate map from uploaded Stage10E.
- Other Python files and SY_regular_basis.json are unchanged legacy imports;
  do not run the old generators or their historical resource policies.

## Run

Requires Python 3, NumPy, SciPy and threadpoolctl. Use the already extracted
directories ORIGINAL_PHYSALIS_10B_RHS_FULL32 and ORIGINAL_PHYSALIS_10D_NATIVE32.
The 10B directory must include P8_B_RHS_AUDIT and mature reference NPZs;
10D must include P8_D_NATIVE, TD_native_fields.npz, TD_preflight.json and
TD_audit.json. All required original data are in the two uploaded result archives.
No new extraction from Nek5000 is required for this study.

From the HPC work root:
```
unzip -n Stage10F_next.zip
python3 -c 'import numpy, scipy, threadpoolctl'
bash Stage10F_next/run_local.sh \
  ORIGINAL_PHYSALIS_10B_RHS_FULL32 \
  ORIGINAL_PHYSALIS_10D_NATIVE32 \
  ORIGINAL_PHYSALIS_10F_FROZEN_NEW
```
This local reproduction is optional: verified results are already included.

Single case:
```
python3 Stage10F_next/Stage10F.py \
 --b ORIGINAL_PHYSALIS_10B_RHS_FULL32 \
 --d ORIGINAL_PHYSALIS_10D_NATIVE32 \
 --case FULL_DEFECT --order 48 --threads 1 \
 --out ORIGINAL_PHYSALIS_10F_FULL_NEW
```
Use a different output directory for every rerun. q64 is optional quadrature check.
The archived 10B/10D data and E5 map are read only.

Optional Slurm reproduction (not needed to reproduce the existing local result):
```
export F10_CODE="$PWD/Stage10F_next"
export F10_B="$PWD/ORIGINAL_PHYSALIS_10B_RHS_FULL32"
export F10_D="$PWD/ORIGINAL_PHYSALIS_10D_NATIVE32"
export F10_OUT="$PWD/ORIGINAL_PHYSALIS_10F_SLURM_NEW"
env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch Stage10F_next/Stage10F.slurm
squeue -u "$USER"
```
32 CPUs per case, at most 4 simultaneous, total 128 CPUs. This is a small
dense local study: HPC re-execution is unnecessary unless independent reproduction
is required. Actual CFD jobs must use 32 MPI ranks; none is provided here.

## Formulation

Let B be the verified native 9R analytical target map (per unit coefficient),
Z=B except CUT_E5, which uses the archived E5 target. N is the native
whole-element matrix set, C the physical-fluid integration set. The matrices
use the same dimensionless coordinates and axisymmetric measure as Stage10A.
Velocity weak momentum rows have been divided by a^2, pressure weak rows by a.

CONTROL: F=0, original targets.
CUT_DEFECT: F = Hs_C Z_u + G_C Z_p - (nu/a) exact_velocity_flux,
where the exact physical exterior Stokes field and normal derivatives are
independent analytic Lamb evaluations. Tests vanish on the artificial outer
patch boundary; flux is evaluated on the actual particle surface.
FULL_DEFECT: F = Hs_N Z_u + G_N Z_p - independently integrated regular-extension
forcing (a*f). This compares BASE target with the continuous regular extension
and includes extension/representation discrepancy, not only quadrature error.
CUT_E5: CUT_DEFECT with the E5 constrained target map and appropriate target
increment relative to BASE.

Force is zero on the artificial outer boundary and radial axis rows. Adding
a physical weak force a^2 F to B in PLAN4 implies a pressure source increment
(after dividing pressure weak rows by a) C_N^T M_N^{-1} F, with the native
assembled mass and gradient transpose. The same F is used in momentum.
This is a local surrogate of that force-insertion path, not a native Fortran
evaluation; global ORTHO response and actual external-face response are frozen.
For each actual mature snapshot, the recorded final pressure RHS is recovered
as (actual_increment_rhs - minus_L_lift)/a. The original pressure residual
is included in the reconstruction. The constrained BDF2 Helmholtz and native
pressure stiffness increments are solved with fixed outer values. No pressure
or velocity overwrite is performed in Nek5000, which is not run here.
The pressure gauge of target increments is anchored at the pressure cage.
All corrections are coefficient-linear; BF is used only for evaluation.

A frozen coefficient derivative Y is obtained from the same pressure/momentum
response and constrained lift. X is the original scalar-product extraction
matrix. J=X Y, beta=.01; the code evaluates rho((1-beta)I+beta J), and solves
(I-J) dc = X trial - c. This is a frozen affine closure, NOT proof of actual
dynamic coefficient stability. BDF and AB histories, extrapolated curlcurl,
convection and external boundary response are frozen. No actual one-step
finite-difference check, new continuity test space or coupled manufactured PDE
solve is supplied. Continuity is measured using native OPDIV, CDTP, and physical
strong divergence; it is not independently imposed. This is a necessary
screen for candidate force responses, not a complete new coupled formulation.

## Validation and decision

4 cases x 2 mature states x 2 quadrature orders = 16 local responses
(each includes baseline, candidate, frozen coefficient equilibrium).
Actual 10B 7776x52 records and 10D 18144x22 records, 32 original MPI rank files
each; native action replay about 1.16e-10. All eight processes exited 0.
Actual final pressure equation replay relative residual <=9.41e-6.
The small algebraic pressure/momentum residuals validate the local linear
calculation, not the physical accuracy. No candidate passed the proposed
strict no-regression screen at both times; the CONTROL can also fail because
reconstructing the actual finite-tolerance pressure and equilibrating coefficients
changes a few diagnostics by more than 1e-6 relative. Do not interpret the
screen as a proof of numerical instability. Do not promote FULL_DEFECT or
CUT_E5 based on their isolated improvements. No new CFD timesteps were run.

Q48 outputs were computed before the CLI threadpoolctl wrapper was added;
q64 used the final wrapper. The mathematical implementation is identical.
Local Python startup emitted unrelated artifact-tool warmup warnings in some
logs; all processes completed and outputs were checked.

The original handover acceptance criteria remain unchanged. Still needed:
actual native force insertion derivative and BDF/AB history response,
a compatible physical continuity/gradient formulation with interface flux,
independent coupled manufactured PDE verification and actual feedback stability.
Only then consider short coupled MPI CFD validation, then full Re100 and
matched-time p-convergence. No additional arbitrary weight sweep is proposed.

## Provenance

Input archives (SHA256):
- Stage10E(1).zip: 4784ec1235a18046c516c455b8f29e76cb3885ce52320f97f8f4197b86cd465a
- NEKPHYSALIS_STAGE10B_RESULTS.tar(1).gz: 17a2fa95b95596575f7a6e73282d9e2f0a90a120a2cad9b5207e1c9e092f9765
- NEKPHYSALIS_STAGE10D_RESULTS.tar(1).gz: 1e1c4df07f942b9ae61a9a0bb27eccb35c243ab9e585279e6853911f22d5b0a3
- NEKPHYSALIS_STAGE9R_COMBINED_RESULTS.tar(1).gz: b1ee581f568515b95eeaa732f0e318abc51c20527faaa6e38416f13e303acd5b
- NEKPHYSALIS_STAGE10C_RESULTS.tar(1).gz: 0ecff3b3d0cc11ec5cddefc339bca173c3e976c7d27519ec49ec2442641331b7

9R archived private core/plan4.f hash:
49e3ac0f115571f95c3ba9fcb3eb2fcf2924747ce28ddf5c672d96e56918efd6
Actual 10B instrumented plan4.f crespsp uses shared B and W, opdssum,
binvm1, CDTP, then QTL, face terms and ORTHO. cresvsp and ophinv use the
same B. Upstream source is only background:
https://github.com/Nek5000/Nek5000/blob/master/core/plan4.f
https://github.com/Nek5000/Nek5000/blob/master/core/navier1.f
No new .rea or .par parameter is introduced.
