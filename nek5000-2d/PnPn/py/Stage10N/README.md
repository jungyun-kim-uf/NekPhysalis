# Stage10N
Frozen-history local physical mixed-space test, NOT global Nek5000 CFD.
Requires existing Stage10D native archive and Stage10J full capture.
Run:
```
bash Stage10N/submit_32.sh ORIGINAL_PHYSALIS_10D_NATIVE32 ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW ORIGINAL_PHYSALIS_10N_LOCAL32_NEW
```
Five independent Slurm jobs, one process and 32 allocated CPUs each, Q48.
Do not submit while other research jobs would exceed the five-job limit.
Each case solves manufactured Stokes+BDF mass forcing and actual saved
steps 20000 and 40000 with frozen coefficients and artificial outer boundary.
No source data modified. No independent numerical wall trace constraint.
Bubble basis is high-order tensor Legendre bubble minus its P8 interpolant;
vanishes at all original nodes and on element faces. Pressure stays P8.
Physical mass/stress/divergence use r-weighted fluid quadrature. Pressure
and velocity cage nodal values remain fixed. The actual forcing is interpolated
from captured native nodal acceleration; it is not newly evaluated convection.
Analytical traction uses cage gauge. No BF fitting or BF comparison in this code.
Extraction recomputed at shell for diagnosis only, not fed back. Field NPZ
stores full velocity coefficients, pressure and original nodal geometry;
additional DOFs ordered by Patch.els and (i,j) lexicographically.
Spectral rank cutoff 1e-12 on diagonally scaled energy/Schur matrices;
dropped modes explicitly recorded. Reported inf-sup uses viscous energy
and fixed pressure/velocity mask, not global inf-sup. Do not promote based on
rank or residual. Compare enriched and P8_nodal_only metrics separately.
Q24 local smoke tests N0/N1 (before extraction diagnostic addition) and N2
(final code) completed; no Q48 or Slurm runtime validation. No global
time integration, wall strong momentum compatibility or BF validation yet.
Reports for local tests included.
