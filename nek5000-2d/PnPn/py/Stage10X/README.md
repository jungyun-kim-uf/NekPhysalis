# Stage10X — feasibility and consistent residual extension

**Research code only; 0 CFD steps; production baseline remains 9R.**
Do not inject any saved field into Nek5000. Do not run a new full CFD as a
result of this package. The independent BF comparison is an oracle for
diagnostic approximation feasibility, never a production fit/force.
The physical mixed prototypes use only captured 10J forcing and original
Lamb-based analytical constraints/traction. They are frozen, local 8-element
problems, not a global time-dependent Navier–Stokes solver.

## Inputs
The package contains an exact extracted subset of the user-provided 10D
native probe archive and 10J capture archive. The existing verified 9R
root is required for the original field and BF reference. No new BF binary
or CFD capture is required. The 10J field is independently cross-checked
against the 9R FP64 checkpoint at t=.4; all 10D native probes are replayed.

## Run (optional independent reproduction, already evaluated locally)
```
sha256sum -c Stage10X_SHA256.txt
unzip -n Stage10X.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
bash Stage10X/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_10X_FEASIBILITY32_NEW
```
One independent Slurm job, one task with 32 CPU cores, no array or
dependency, default account/QOS/partition. The default bounded mode
includes all feasibility cases plus all three physical prototypes.
`full` additionally recomputes the deliberately ill-conditioned unbounded
least squares; `prototype` executes only P2. Python requires numpy,
scipy, threadpoolctl; the original reader does not require pymech.
Results: `analysis/report.json`, and diagnostic NPZ fields for prototypes.
`X_COMPLETE` indicates successful execution, not physical success.

## Mathematical distinctions
A–E: diagnostic approximation feasibility, no PDE requirement.
F: frozen incremental native momentum equation with actual residual offset
kept fixed (same captured RHS and baseline solver tolerance).
G: F plus incremental native pressure equation. Not a global proof.
C–D retain all original 9R fixed node constraints; D uses live linear
scalar-product matching with coefficient-dependent target increments.
E releases interior velocity/pressure constraints but preserves exterior
velocity cage, outer values, axis condition, and matching.
Five BF-based normalized RMS goals (Un, Ut, pressure, traction, near-wall);
joint RMS <=1 is necessary, not sufficient. Maximum slip, global exterior
error, continuity and time integration are not included in these five
bounds. The near-wall grid is fully covered by the patch.

Bounded mode uses the same five metrics and a Euclidean bound on the
normalized nodal state change (u scale 1 m/s, p scale 1 Pa), diagnostic
radii .1, 1, 10 RMS. The dual lower bound follows Cauchy–Schwarz and is
valid for the selected affine subspace and budget up to floating-point
and rank determination error; not a theorem for every global solution.
Unbounded LS rank truncation can produce large unphysical ghost values.
No BF-fit state is production admissible.

P0/P1: local physical stress mixed equation and analytical inner traction;
P0 retains interior constraints; P1 releases them.
P2: new residual extension, obtained by solving the solid energy
stationarity condition with exterior residual DOFs fixed. Uses same
extension in trial/test spaces and solves coefficient equation jointly.
The physical load is the actual captured 10J BDF/AB vector, interpolated
on the fluid domain, not a recomputed self-consistent history. Inner
traction is homogeneous Lamb traction (with constant gauge shift).
The extra velocity cage and analytical inner traction may overconstrain
the physical problem. No independent exact wall constraint, no direct
forcing, no post-solve overwrite, no new `.par`/`.rea` keys.

## Local validation (8 BLAS threads, GL32 physical quadrature)
See validation/unbounded_and_P0_P1.json, bounded.json,
P2_energy_extension.json. These reports were generated in separate
local invocations during development; final consolidated launcher adds
a local-screen flag. The local P2 matrix is full rank and the energy
extension stationarity is roundoff, but pressure/traction and slip fail
badly. P0/P1 also fail. Do not promote any case. There is no successful
new production Fortran implementation here.
