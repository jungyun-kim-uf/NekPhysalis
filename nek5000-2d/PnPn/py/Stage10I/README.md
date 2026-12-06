# NekPhysalis Stage10I: overlap-shell residual coupling

## Scope and status
This is a NEW local physical-domain solution method, not a production Nek5000
time integrator. It builds on the executed Stage10H stress-divergence LS
formulation. 9R remains the immutable production baseline. No exact numerical
wall trace, IBM forcing, or post-solve production-field overwrite is used.
The local patch contains 8 P8 elements (561 scalar nodes), with the original
GLL/GLJ geometry, existing cages and fixed outer patch boundary.
The exact Original Physalis Lamb evaluation and extraction matrix from earlier
stages are reused. BF is evaluation-only.

The goal is simultaneously reduced raw surface slip, pressure/traction errors,
strong/weak continuity and stable coefficient feedback, then global p-convergence.
A single low wall compatibility number is not a promotion criterion.

## New formulation
Use dimensionless position x/a and U=1 m/s, rho=1. Existing H least-squares
residuals: strong physical stress-momentum residual, strong continuity,
inter-element traction jump, and analytical sphere traction. Add residuals
on the existing extraction sphere q/a=1.14 (NOT the true wall):
- radial velocity difference to coefficient-dependent Lamb solution;
- tangential velocity difference;
- area-mean-free pressure difference.
Scale the shell squared residual by radius^2/(radius-1), with weights from the
existing extraction quadrature; pressure is scaled by rho*U in the velocity
units (rho=U=1 for this case). This scale is a proposed model choice, not a
proved optimum. Finite-Re flow need not equal the local Stokes analytical
solution over the whole shell. The shell residual can therefore conflict with
the true momentum solution; this is why independent BF validation matters.

The coefficient equation c=E_h(u,p) is eliminated exactly for actual local
samples, not enforced as a penalty. Manufactured controls hold the known
coefficient fixed and report the resulting extraction error. The exact
pressure constant is removed only from pressure-shell matching.
All cases preserve original constrained degrees of freedom and fixed outer
patch values; only the permitted E5 coefficient-linear target map is used.
No BF data or true-surface velocity objective is used in optimization.

Cases (32 CPUs per case; 5 max):
  E5_LS       H control, same quadrature
  E5_RADIAL   add radial shell matching
  E5_VELOCITY add both velocity components
  E5_VP       both velocities and gauge-free shell pressure
  E5_VP_DIV   E5_VP plus exact physical weak continuity (free pressure tests)

## Data and execution
Requires already existing extracted directory roots:
  ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL
  ORIGINAL_PHYSALIS_10B_RHS_FULL32
  ORIGINAL_PHYSALIS_10D_NATIVE32
Also requires numpy scipy threadpoolctl, the original Nek5000 environment for
the MPI capture (NEK_BASE, default inherited from 9R script).
Do not rerun completed steady local cases unless independent replication is needed.
The included validation_* folders contain new Q24 results from actual t=.4/.8
9R-derived snapshots, plus fixed-coefficient manufactured tests.
Local tests used available CPU resources (1–4 BLAS threads), not a 32-rank run.

To run the useful next HPC step (actual vector capture + BDF2 residual solves):
  bash Stage10I/submit_pipeline.sh \
    ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL \
    ORIGINAL_PHYSALIS_10B_RHS_FULL32 \
    ORIGINAL_PHYSALIS_10D_NATIVE32 \
    ORIGINAL_PHYSALIS_10I_ACTUAL32_NEW

The last path MUST NOT exist. The script prepares both immutable 9R-derived
capture cases and submits an afterok chain:
  10-step MPI capture -> smoke audit -> 40000-step MPI capture -> full audit
  -> 5 local BDF2 candidate solves in array 0-4%5.
Each job is 32 CPUs (MPI capture is 32 MPI ranks; Python is one process with
32 BLAS threads). No account, QOS or partition overrides. The five candidate
jobs cannot overlap the prerequisite jobs if submitted by this pipeline.
Do not independently submit other cases that would violate the 5-case limit.
If any predecessor fails, later jobs will not run; inspect logs and cancel
dependency-blocked jobs rather than resubmit blindly. Job IDs are recorded
in jobs.txt. If submission fails mid-chain, the already submitted IDs remain
in jobs.txt. The script does not cancel jobs automatically.

The full 9R rerun is necessary because the old 10B scalar CDTP result cannot
uniquely reconstruct the 2-component BDF/AB vector forcing. The capture is
read-only instrumentation (inherited Stage10G source); no new physics is
applied during this 9R run. Actual candidate residual uses the same-run
vector forcing from capture; body-force vector is obtained from recorded
native element bfx,bfy divided by local mass then interpolated. It does not
recompute history for the modified candidate. BDF2 mass coefficient is 1.5*a/dt.
Do not add convection twice (explicit convection is already in the load).
This remains a frozen-history local response, NOT modified global time
integration, even with capture. The pressure normal equation derives from
the same momentum residual, not from simply modifying PLAN4's pressure RHS;
native pressure residual is recorded before/after for comparison, not asserted
to vanish for this new formulation.

After completion:
  python3 Stage10I/screen.py \
    --root ORIGINAL_PHYSALIS_10I_ACTUAL32_NEW/actual_residual \
    --out ORIGINAL_PHYSALIS_10I_ACTUAL32_NEW/screen.json
The screen checks no regression vs same-run baseline (Un, Ut, maxima, wall
compatibility, strong/weak divergence, BF pressure/shear/traction at t=.4),
absolute wall/BF targets, stationary convergence, derivative and coefficient
closure. It NEVER promotes a local solution to production. Global BF exterior
and near-wall velocity, dynamic stability and p-convergence are still required.

Optional local reproduction (Q24):
  python3 Stage10I/Stage10I.py --b ORIGINAL_PHYSALIS_10B_RHS_FULL32 \
    --d ORIGINAL_PHYSALIS_10D_NATIVE32 --out LOCAL_I_VP_NEW \
    --case E5_VP --order 24 --threads 32
Without --capture, this is steady nonlinear LS. --bdf-manufactured is an
independent BDF2 analytical-load test, not a substitute for real vector capture.

## Evidence and limitations
All five Q24 local cases finished (manufactured, t=.4, t=.8) and are included.
The local results do NOT meet promotion criteria; no CFD steps were performed
for the new coupled formulation. Full capture and actual-vector candidate
pipeline input preparation was verified locally against original 9R manifests;
both short and full cases generated 166 verified inputs. No Slurm submission,
MPI linking/runtime or actual vector-capture validation was performed here.
Original archive contents remain unchanged. An unrelated Python startup
spreadsheet warmup warning occurred in the sandbox; Python solver processes
returned zero and reports were generated.

The steady nonlinear LS is a new physical residual solver, not a proof of
stability/consistency of the original PLAN4 split. The capture instrument is
read-only. Do NOT copy local increments into 9R fields as a production method.
Next decision must use actual BDF/AB vector data, not another steady weight
sweep. If the local screen fails, retain 9R and analyze the signed trade-off;
if it passes, implement and validate a global residual-consistent solve with
history update and independent p-convergence. No undocumented .rea keys added.

Additional executed tests: E5_VP Q32 steady (all 3 samples) and Q24 BDF2 manufactured; included as check_* and quadrature_Q24_Q32.json. No actual vector capture was available.
