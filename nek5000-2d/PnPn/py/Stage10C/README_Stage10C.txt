Stage10C: zero-CFD-step local Schur and joint reachability diagnostic
===================================================================
Resource: ccmt account / ccmt QoS, one node, 8 single-thread Python workers.
This does not run Nek5000 or advance the CFD. Requires Python with NumPy and
SciPy; all previous project Python modules used here are bundled. No SymPy,
CVXPY or MPI Python library is required. Preserve the previous 9R/10B inputs.

From the run directory:
  unzip -n Stage10C.zip
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 Stage10C/Stage10C.py prepare --previous ORIGINAL_PHYSALIS_10B_RHS_FULL32 --out ORIGINAL_PHYSALIS_10C_LOCAL_CCMT8
  python3 Stage10C/Stage10C.py check --out ORIGINAL_PHYSALIS_10C_LOCAL_CCMT8
  bash Stage10C/submit_Stage10C.sh ORIGINAL_PHYSALIS_10C_LOCAL_CCMT8
  cat ORIGINAL_PHYSALIS_10C_LOCAL_CCMT8/TC_COMPLETE
  python3 Stage10C/Stage10C.py analyze --out ORIGINAL_PHYSALIS_10C_LOCAL_CCMT8
  python3 Stage10C/Stage10C.py collect --out ORIGINAL_PHYSALIS_10C_LOCAL_CCMT8 --archive NEKPHYSALIS_STAGE10C_RESULTS.tar.gz

The package needs the ACTUAL completed 10B case directory, including
P8_B_RHS_AUDIT/tb_rows_rank*.dat, tb_rhs_history.dat, QH_RULE.dat,
QH_INPUT_SHA256.txt, QH_COMPLETE, TB_COMPLETE, root reference NPZs and
TB_REFERENCE_SHA256.txt. It does not use or modify the 9V/9Z CFD runs.

Each of 8 workers handles one time (step 20000 or 40000) and one study:
NATIVE_WEAK: exact Schur for -G^T u=0.
NATIVE_STRONG: native quadrature projected strong divergence.
PHYSICAL_DIVERGENCE: physical-fluid projected strong divergence, native
momentum H/G; separate cut H/G control. Native mass or positive diagonal
of cut consistent mass is used only for row scaling; not pointwise RMS.
EXTENSION_REACHABILITY: pressure-only control from physical PPE;
bounded fictitious interior velocity changes, projected-row or L2 volume
objective; joint pressure and ghost changes, bounded and strict variants.
All solves are linear/frozen increment problems on the actual 8-element
patch. H retains mature BDF2 mass. Artificial outer boundary values and
exterior velocity cage/pressure constraints are fixed. The native strong
divergence matrix is independently assembled, not verified against raw OPDIV
rows (10B did not export those); the native gradient/stiffness replay is
from 10A/9Y and 10B. Cut H/G control preserves cut momentum increment,
not original native momentum increment. No full/global coupled BVP claimed.

Joint feasibility uses actual field and chosen trust budgets (25% of the
physical-PPE pressure shift in native-mass norm and 5% of existing ghost
norm), a physical volume divergence objective, and PPE-only wall error caps
with 1e-6 relative slack. Strict additionally caps wall divergence,
Lamb shear, normal traction, and coefficient extraction mismatch.
These are feasibility bounds ONLY, not an added trace constraint or forcing
in production. BF is used for independent validation at t=0.4, never in
the objective or caps. A feasible solution is evidence of local reachability,
not an implementable coefficient map. SLSQP failure is not infeasibility.
Do not use the unbounded or exact-Schur diagnostic fields as restarts.
No full CFD modification is included. Local validation all workers passed;
remote Slurm execution remains untested. Failed job: collect available logs,
do not resubmit into existing result directories.

Stage10C_verified_summary.json contains locally executed results from
the uploaded full 10B archive. Stage9V_9Z_10B_verified_audit.json contains
independent input, binary, wall-gradient and signed-row checks.
