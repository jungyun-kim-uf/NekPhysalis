# Track D05: A3 / E recovery r4
Four separate **direct full runs**, no smoke gate and no new physical acceptance threshold.
Original decks are not modified. Use the same NEK_BASE as the archived packages.
Run `bash submit_all.sh --dry-run` and `bash submit_all.sh`.
A3 and E subdirectories have independent private core copies and existing submit tools.
All cases retain Re=100, P=6, N=4, original sampling radius/quadrature,
fixed outer domain/BCs, velocity targets and pressure tolerance.
No unapproved Lamb regularization or post-solve velocity modification.
## A3
Parent: A3D3 SamplingRefinement r1, h/a=.125, P6. Previous pressure
GMRES failed on step 1: residual 2.13039e13 after 10000 iterations;
initial residual 43.7468, tolerance 1e-6. Reconstructed structured geometry
predicts four exterior GL rows on four fully frozen surface-touching
elements. This is a geometric model, not proof of the actual native mask.
At runtime a3_frozen uses the actual synchronized stationary velocity
masks to identify elements with zero free velocity DOFs. All pressure
rows on such elements are removed from the pressure correction space
(the geometric inside mask already removes most of those rows).
This is not a Lamb pressure cage, changes no velocity DOFs and leaves
every other pressure test row unchanged. Both GMRES/PCG projectors,
operator diagnostics and retained/excluded native divergence counts
use the new projector; original raw exterior divergence is not hidden.
a3_extra_null_rows.dat columns: step, extra exterior row count, time,
RMS raw mass-inverted RHS on extra rows, max absolute raw mass-inverted
RHS, unmasked-output native masked-Schur action norm for the extra-row
marker. The RHS is recorded after dt/BDF scaling and before projection.
Its divergence cannot be corrected if all its velocity support is
prescribed. Check the extra count and Schur norm, do not assume rank
completeness. The solver fix is a candidate and has not run on HPC.
Keep original dt=1e-5, 100000 steps, 32 MPI, 72 h.
## E
Parent: E CageElements r3 h/a=.5 P6. Previously failed at t~.050465;
CFL at abort 11.297. Full cage radial range .5 to 1.58113883;
q/a=1.601972163417523. Same original analytical continuation.
Three identical configurations differing only in dt, plus read-only
CFL instrumentation (and 96h per case): 1e-6, 5e-7, 2.5e-7;
t_final=1, regular field outputs at .2,.4,.6,.8,1.
Run all; no mandatory pilot. This is the professor's requested timestep
test, NOT a proven stability fix. Quarter dt may exceed 96 h depending
on cost; previous mean step cost implies ~73 h at 4e6 steps if unchanged.
If reduced dt fails, diagnose locations and discuss Lamb continuation
regularization before changing the mathematical formulation.
e4_regional_cfl.dat: step, region(1 free exterior,2 cage,3 free interior),
metric(1 CFL,2 actual speed,3 prescribed target speed), winning MPI rank,
global element ID, pre-step solver time, dt, max value, z/a, r/a, s/a.
Uses the native unit-dt cflf already computed by SETDT, scaled by actual dt.
A cage node overrides element zone even on shared edges. Writes every
1e-4 physical time, every step when global CFL >= .25, before CFL abort.
Velocity units = Uinf=1. e4_coefficients.dat: step,n,time,Praw,Phiraw,
Pcommitted,Phicommitted. e4_cage_geometry_rank*.dat: global element,
minimum native node s/a, maximum native node s/a (one record per cage element).
No change to the time-dependent original coefficient relaxation or projection.
## Results
`bash postprocess_all.sh` (E region plots also available during failure
via `cd E && python3 plot_e4.py`).
`bash collect_results.sh` creates two compact summary archives; send both.
For raw native data only when requested use the existing branch
`bash collect_results.sh --endpoint CASE_NAME`.
Do NOT combine the three E timestep variants as different mesh points
in a convergence plot. Verify full-time outputs and approach to steady
state before merging a recovered point into the prior h-refinement table.
## Test limitations
No Fortran compiler is available here (mpifort wrapper cannot find gfortran).
Static hashes, Slurm syntax, metadata/time, geometry reconstruction,
and plotting syntax checked. No compilation or physical trajectory tested.
