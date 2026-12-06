# Stage10U — Physically forced spherical-harmonic transport (diagnostic only)

## Goal
Stage10T's actual CFD showed that changing only the Lamb coefficients via a radial
intercept reduces analytical pressure error but worsens raw SEM slip and near-wall
velocity. U tests a different hypothesis: the radial dependence of the extracted
coefficients is partly caused by the inertia term in the Navier–Stokes equations.

No source code of Nek5000 is modified here. No new CFD is launched. No BF data
is used as a production target, fitted coefficient, or forcing. This is the
validation gate before implementing a **paired, live** finite-Re matching field.

## Equation and convention
Dimensionless spherical radius x=s/a; velocity scale Uinf=1 m/s, pressure scale
rho*nu*Uinf/a = 0.02 Pa, rho=1, a=.005, nu=1e-4. Axisymmetric no swirl.
For mode n, L=n(n+1), radial velocity U Y_n, tangential V d_theta Y_n,
pressure P Y_n. W=V'. The projected forcing (fr,ft) is the physical material
acceleration times a^2/(nu*Uinf), with no imposed production body force.
The dimensionless no-stress Stokes equations with that forcing are

    U' = (L V - 2 U)/x
    V' = W
    W' = ft + P/x - 2 W/x + (L V - 2 U)/x^2
    P' = L*(W/x + (V-U)/x^2) - fr

The particular state has U=V=W=P=0 at x=1. Hence the modeled particular solution
has zero wall velocity, pressure and tangential shear, and zero radial normal
derivative from continuity. This is an analytical decomposition, NOT an
independent constraint on raw SEM. The original Lamb scalar products are then
applied to the measured field minus the particular solution at q=1.14. Other
shells and radial velocity are held out of this scalar-product extraction.
No negative radial extrapolation weights, no BF fitting. The particular field
must be included in a future paired cage formulation; changing coefficients
alone would repeat the Stage10T mistake.

## Usage (HPC; default 32 CPUs per job)
Run from the project root:
```
sha256sum -c Stage10U_SHA256.txt
unzip -n Stage10U.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
BF=/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24/set0.f00004
bash Stage10U/submit_32.sh "$BASE" "$BF" ORIGINAL_PHYSALIS_10U_TRANSPORT32_NEW
```
Default submits only U0_BF_BINARY: the independent original BF checkpoint
interpolation/gradient diagnostic that could not be run locally. 1 node,
1 Python task, 32 CPUs, up to 32 processes for radial shell sampling; BLAS
threads limited to 1 to avoid oversubscription. No array, dependency, account,
QoS or partition specified. Optional previous BF checkpoint set0.f00003 is
used if present; its header and geometry must match. A snapshot secant is
NOT an instantaneous BDF derivative. Both convective-only and secant results
are separately reported.

To reproduce the three completed local 9R/T analyses on HPC, use a NEW output
directory and a fourth argument:
```
bash Stage10U/submit_32.sh "$BASE" "$BF" ORIGINAL_PHYSALIS_10U_REPLAY32_NEW \
    "$PWD/ORIGINAL_PHYSALIS_10T_MATCH32_NEW"
```
This submits 4 independent jobs (128 CPU cores), including BF. It is not
necessary to reproduce the already completed local results. Do not submit
both commands at once.

The BF input SHA256 is pinned to the Stage10O report. The common reference NPZ,
9R checkpoints, and optional T checkpoints are hash-checked before submission.
No original case is modified. Outputs must not exist.

```
cat ORIGINAL_PHYSALIS_10U_TRANSPORT32_NEW/jobs.txt
squeue -u "$USER" -o "%.18i %.26j %.8T %.6C %.10M %R"
find ORIGINAL_PHYSALIS_10U_TRANSPORT32_NEW -name report.json -print
tar -czf NEKPHYSALIS_STAGE10U_RESULTS.tar.gz ORIGINAL_PHYSALIS_10U_TRANSPORT32_NEW
gzip -t NEKPHYSALIS_STAGE10U_RESULTS.tar.gz
```
The job performs postprocessing automatically; no QH_COMPLETE marker is
expected because this is not CFD. The final report has two resolutions,
33 radial samples/QE16 and 65/QE32; force arrays are stored as NPZ.

The locally executed archived BF preflight can also be reproduced using
`stored_bf_U.py` and the small original O1 shell files included in `bf_shells`.
Run as a scheduled analysis if desired; it is not required for the default job.

## Verification and limitations
- Synthetic forced poloidal field, independent analytical forcing, and
  homogeneous Original Lamb propagation are tested in `selftest()`.
- Actual 9R, T1 and T2 archived fields at t=.4 were analyzed locally, using
  coarse previous snapshots (.2 or .3) for an explicitly labeled secant
  sensitivity, not actual instantaneous time acceleration.
- Archived common BF interpolation includes velocity gradients at 48 radial
  rings. The stored BF calculation uses those gradients, not new BF binary
  interpolation. Original O1 Q64 shell samples provide the observation values.
- Full BF binary interpolation/gradient, geometry, and parallel HPC runtime
  remain untested locally. The optional secant assumes the earlier BF field
  is on the same mesh; if not, it fails rather than silently interpolating.
- Convective forcing is strong-form postprocessing of the stored SEM field,
  not native dealiased AB or BDF capture. HN5 omits n>5 and n=0 pressure
  variation; pressure comparisons remove gauge only, not radial variations.
  Per-shell cross-shell pressure metrics remove a shell constant and cannot
  validate radial n=0 pressure. No physical model error bound is implied.
- q=1 at BF uses the exact fixed/no-slip force limit zero. For SEM, actual
  wall samples are used, so spurious numerical wall velocity is not masked.
- 33/65 radial and QE16/32 comparisons test numerical integration sensitivity
  but do not prove convergence of the original CFD. The BF geometry is not
  an exact sphere. BF error is independent evaluation only.
- The next production candidate is a **paired** analytical lift
  Lamb(c)+particular(actual material acceleration), not an extraction-only
  correction. That requires native instantaneous force capture, time-phase
  consistency, and actual 32-rank CFD validation. None is implemented here.

## Local evidence
`validation/` contains actual T report, three executed transport reports,
stored BF preflight report and a local validation summary. The archived BF
result at q=1.14 is pressure 0.630%, traction 0.717%, composite near-wall
velocity 0.799%. For 9R the corresponding values are 1.099%, 1.640%, 2.773%.
These are reconstructed model errors, NOT raw SEM CFD accuracy. No production
promotion; 9R remains baseline.
