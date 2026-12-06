STAGE10A — physical-domain local weak-form verification (0 CFD steps)
=====================================================================
This package is independent of production Nek5000 time integration.
It uses 8 single-threaded Python processes (ccmt account and QoS, no partition)
for the eight local diagnostics. No Fortran sources or previous runs are modified.
Required: Python 3, NumPy, SciPy, Slurm for optional parallel execution.

Use from the usual NekPhysalis run directory:
  unzip -n Stage10A.zip
  python3 Stage10A/Stage10A.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_10A_OPERATOR_CCMT8
  bash Stage10A/submit_Stage10A.sh ORIGINAL_PHYSALIS_10A_OPERATOR_CCMT8
  cat ORIGINAL_PHYSALIS_10A_OPERATOR_CCMT8/TA_COMPLETE
  python3 Stage10A/Stage10A.py analyze --out ORIGINAL_PHYSALIS_10A_OPERATOR_CCMT8
  python3 Stage10A/Stage10A.py collect --out ORIGINAL_PHYSALIS_10A_OPERATOR_CCMT8 --archive NEKPHYSALIS_STAGE10A_RESULTS.tar.gz

Alternative local sequential run, no Slurm: after prepare, run
  for i in $(seq 0 7); do python3 Stage10A/Stage10A.py worker --out ORIGINAL_PHYSALIS_10A_OPERATOR_CCMT8 --rank "$i" || break; done
  python3 Stage10A/Stage10A.py analyze --out ORIGINAL_PHYSALIS_10A_OPERATOR_CCMT8

Never reuse a partially populated output directory. The old baseline is read only.
Stage10A_verified_summary.json contains the actual local verification results,
including all eight completed workers using archived 9R data. A new HPC run
reproduces this test; no additional CFD is required.
native_9Y_control_rows.dat contains the actual 324 rows for the classical/HN5
BASE controls extracted from the archived 9Y MPI logs. The script checks
independent native matrix actions and assembled masses against these rows.

Scope and limitations:
- 8-element connected local patch, 561 assembled scalar degrees of freedom.
- Existing masks used on the two cut elements, plus exact (manufactured)
  or frozen 9R (mature) values on the artificial rectangular outer boundary.
  Masks elsewhere in the patch are not claimed to be exact production masks.
- Classical and HN5 manufactured problems solve the pressure Poisson equation
  then two viscous velocity equations; this is not a monolithic incompressible solve.
- Mature tests use a continuum divergence-free pressure source from the actual
  frozen velocity derivatives, not the complete transient PLAN4 RHS.
- Exact Lamb wall Neumann data are known in the manufactured tests; mature data
  use Lamb as the modeled flux, not an independently exact Re100 flux.
- Full-domain plus wall flux is an algebraic ablation, not a physical PDE.
- CUT_OUTER explicitly truncates poorly conditioned modes; its large fictitious
  pressure DOFs preclude direct adoption in a production solver.
- No new MPI executable, global solve, production pressure update, velocity overwrite,
  or feedback evolution. No validated production improvement is claimed.
- All worker tests and bash syntax checks were executed locally; Slurm scheduling
  has not been tested on the remote cluster.
