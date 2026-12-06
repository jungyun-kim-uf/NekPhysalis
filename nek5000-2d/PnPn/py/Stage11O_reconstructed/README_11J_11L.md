# Stage11J–11L: local research continuation from archived 11E E2
## Scope
This is an ACTUAL local computational result package, not a global Nek5000
production case. No HPC job submission, no BF forcing, no existing case edits.
The prior conversation's 11F–11I source/results were not in the active filesystem.
We reconstructed from E2_state.npz and E2_report.json from the supplied
Stage11B_11E(2).zip. E2's stored exterior boundary was used in all steady
comparators. It is not a new 9R FP64 field interpolation.

## Files
- outer_11J.py: generalized full-element P_N/P_M DG-pressure mixed outer solver.
- research_11J.py: actual pressure/tangential scalar-product feedback, conservative
  weighted L2 face projection with analytical tangent/axis values and zero total
  hole flux, condensed Newton using implicit inner and outer derivatives.
- transient_11K.py: BDF1 startup/BDF2, EXT1/EXT2 convection, modal implicit
  mass term, constant linear condensed response for fixed time step and order.
- transient_11K_v1.py, transient_11K_v2.py: preserved earlier test versions.
- modal_kernel_11L.f90, modal_replay_11L.f90, export_11L.py: actual standalone
  compiled and replay-tested Fortran inner kernel, face projection and coefficient
  closure using local Python mixed-SEM response fixtures. NOT a Nek5000 adapter.
- audit_BF_11J.py: direct BF audit when the original NPZ is provided; syntax
  checked, NOT executed against real BF (file missing).
- results/: actual saved states/reports; includes Fortran fixtures/replay logs.
- *.log: actual local run logs, including aborted/failed attempts.
- independent_steady_audit.json: independent 37-radius overlap, direct
  full-HN16 IVP particular subtraction and extraction, and independent drag
  integration of J7/J8. BF bounds conditional as labeled.
- decision_11J_11L.json: status and failure history.
- original dependency Python modules from the supplied 11E ZIP retained.

## Reproduce selected calculations (new output names only)
Requires Python with numpy/scipy/threadpoolctl; for standalone Fortran,
gfortran with LAPACK/BLAS. All runs are local, one CPU thread per case.
```
python3 research_11J.py --name REPLAY_J7 --degree 10 --pdegree 8 --transfer l2 --q 1.6
python3 research_11J.py --name REPLAY_J8 --degree 12 --pdegree 10 --transfer l2 --q 1.6
python3 transient_11K.py --name REPLAY_K5 --step .1 --steps 10 --no-convection
python3 transient_11K.py --name REPLAY_K6 --step .05 --steps 20 --no-convection
python3 transient_11K.py --name REPLAY_K7 --step .025 --steps 40 --no-convection
python3 transient_11K.py --name REPLAY_K8 --step .004 --steps 60
python3 transient_11K.py --name REPLAY_K9 --degree 10 --pdegree 8 --modes 16 --step .004 --steps 100 --mature results/J7_P10_L2_q16/last.npz --perturb .01
python3 transient_11K.py --name REPLAY_K10 --degree 10 --pdegree 8 --modes 16 --step .004 --steps 100 --mature results/J7_P10_L2_q16/last.npz --cold
gfortran -O2 -fcheck=all -ffree-line-length-none modal_kernel_11L.f90 modal_replay_11L.f90 -llapack -lblas -o modal_replay_11L
./modal_replay_11L results/L1_fortran/fixture.txt
./modal_replay_11L results/L2_fortran/fixture.txt
```
`--step` is dimensionless t/a with U=1. Physical dt = a*step; .004 is 2e-5 s.
K5–K8 use exact two-level manufactured histories to isolate time accuracy.
K9 starts from two duplicated perturbed histories; K10 starts at zero, BDF1
then BDF2, artificial smooth outer boundary ramp for local startup testing only.
No new BF comparison is claimed. J7/J8 use q/a=1.60, changed deliberately
from 1.50 to coincide with the inner boundary; exact closure at q=1.60
does NOT imply exact closure on all overlap spheres.

## Native integration boundary
Need actual 9R input/provenance and core, BF reference, and native MPI
build/link/response tests. The local steady outer equation is a monolithic
mixed P10/P8 solver, not legacy 9R PNPN P8/PLAN4. Nek5000 PNPN-2 uses
PLAN3 in the public driver, but the actual private core must be inspected.
A fixed-step linear affine response can be cached for each BDF order only
after verifying actual native pressure/velocity operator, BC masks, pressure
gauge, history and solver-state replay. Do not apply the local Python response
to native Nek arrays. No post-solve overwrite masquerading as a solution.
A native P10/P8 element-hole geometry has 6398 full elements if the original
two cut elements are removed; retain all other geometry and physical BCs.
The actual `.re2` must be audited before using this assumption. No new `.rea`
parameters or undocumented `.par` keys.

## No new full run
Need the existing `NEKPHYSALIS_STAGE9R_COMBINED_RESULTS.tar.gz` or equivalent
verified original source, case and BF reference. No new computation is
required to supply this archive. See collect_existing_inputs.sh if the
full archived results are not available. Full run is NOT ready.
