# Stage10Z: flux compatibility, finite-Re inner transport, and modal interface closure

**Local steady 8-element research prototype only. No Nek5000 global MPI
integration, no new time steps, no production promotion. Keep 9R immutable.**
The physical raw SEM wall trace is not defined in the Stage10Y/Z hybrid
architecture. Do not count the exact analytical wall trace as a raw SEM result.

## Why this stage
Stage10Y HPC archive reproduced the local solution but failed its physical gate.
The prescribed 9R patch boundary carries nonzero axisymmetric net flux
(0.005275372713 in coordinates normalized by a, or 8.28653608e-7 m^3/s).
For the diagnostic only, a smooth normal velocity profile is subtracted on
both z faces; it vanishes at the outer corners. This is not an assertion
that a globally corrected solution has those boundary values.
The correction is BF-blind. Report its magnitude and both fluxes.

The inner particular field is computed from modal material acceleration
(steady convection, dimensionless x=z/a,r/a; no time derivative in this
local steady model). n=1..5 forced radial transport plus radial mean
pressure mode n=0 are retained. Zero wall state for particular components.
Separate splines on both sides of the interface; no smoothing across it.
For live cases the source uses the current inner analytical composite field
inside RI=1.10 and current outer SEM composite outside RI, through Q=1.14.
A fixed Picard relaxation 0.5 is used, not tuned to BF. Source fixed-point
residual is reported separately from the Newton residual.
All modes use the same P8 outer velocity, continuous P6 pressure residual
and fixed original HN5 Lamb functions from Stage10Y, not native PLAN4.

## Cases (independent jobs)
- `trace`: symmetric Nitsche as in Y; particular used in the inner model,
  in the velocity mismatch and subtracted before actual scalar-product
  extraction. Outer PDE solves total Lamb + SEM residual with no particular
  artificial outer cutoff. Fixed coefficients are not used.
- `mortar`: replace Nitsche interface terms by 11 independent moments
  (normal n=0..5, tangential n=1..5) and unknown traction multiplier.
  Use ordinary physical-domain divergence with mean pressure gauge.
  Retain corrected scalar-product matching as coefficient closure.
- `traction`: **non-Physalis comparator only**. Same mortar, replace the
  10 extraction equations with 10 nonconstant modal weak traction balance
  equations. Actual scalar-product residual is an independent diagnostic,
  not enforced. The mean normal multiplier represents the relative pressure
  level. A weak multiplier is not identical to a strong physical stress trace.
- `lift` (optional via Python CLI only): negative control with particular
  lift extended outside Q and smoothly tapered to zero at 1.40a.
  This was screened out; not submitted by the default launcher.

Each case evaluates homogeneous, frozen (9R-derived source, diagnostic),
and live source updates. The supplied local reports used 12 live updates
(6 for the discarded lift control, GL24); the final launcher permits
20 updates, with stopping tolerance 1e-5. GL32, 17 radial sample points
per inner/outer interval, QE24 split-angle projection (not a full independent
convergence study). The exact Lamb and independent forced ODE/gradient
self-tests run at startup. BF reference is used for metrics only, never in
outer-boundary correction, equation assembly, or coefficient/source closure.

## Run (optional independent reproduction)
From the existing HPC root:
```
sha256sum -c Stage10Z_SHA256.txt
unzip -n Stage10Z.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
python3 -c "import numpy, scipy, threadpoolctl"
bash Stage10Z/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10Z_INTERFACE32_NEW
```
All three jobs independent, one task x 32 CPU cores, one node, no array,
no dependency or explicit account/QOS/partition. Optional third argument
`trace`, `mortar`, `traction` selects one case. The existing output directory
is rejected. No edits to .usr, .par, .rea or private core. No BF raw binary
required; original 9R inputs and checkpoint/reference verified by existing
verify_base routine.

```
cat ORIGINAL_PHYSALIS_10Z_INTERFACE32_NEW/jobs.txt
squeue -u "$USER" -o "%.18i %.26j %.8T %.6C %.10M %R"
find ORIGINAL_PHYSALIS_10Z_INTERFACE32_NEW -name Z_COMPLETE -print
tar -czf NEKPHYSALIS_STAGE10Z_RESULTS.tar.gz ORIGINAL_PHYSALIS_10Z_INTERFACE32_NEW
gzip -t NEKPHYSALIS_STAGE10Z_RESULTS.tar.gz
```
Each case writes `analysis/report.json` and state NPZs. `Z_COMPLETE` means
script completed, not physical success. No separate audit job.
Independent reproduction is not needed just to rediscover the local negative
results. Do not automatically submit full CFD.

## Validation scope and limitations
Local calculations use 4 BLAS threads; the final launcher requests 32.
Final code self-tests passed for all three models; final-source smoke
GL24 mortar passed with zero live updates. Supplied 12-update local reports
were produced before adding final gate/holdout fields and startup self-tests,
but with the same equation assembly and source iteration; separate posthoc
holdout and multiplier analyses are provided. The final 20-update jobs have
not been run on HPC. All candidates fail physical targets; traction comparator
also fails actual scalar-product closure. These are not proofs of global
infeasibility. Local outer boundary velocity is approximate 9R data; flux
correction changes it. No native BDF/AB, no moving particle, no 3D, no full
global cut-stability proof. No independent nonzero correction manufactured
test was rerun for these new mortar variants; exact Lamb consistency tests
do not establish general accuracy. Inner nonlinear residual outside HN5
projection is not controlled; no production gate may be inferred.
