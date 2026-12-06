# NekPhysalis Stage10J / Stage10I recovery (32 CPU policy)

## Goal and evidence
9R stays immutable. Original Lamb solution, existing scalar-product extraction,
coefficient-dependent cage, uniform mesh, existing force convention, and no
independent true-wall trace constraint are retained. Target raw SEM Un/Ut RMS
<=1e-4 m/s, maxima <=1e-3; matched BF exterior <=0.1%, near-wall <=0.5%,
gauge-free pressure and total traction <=1%; physical continuity, wall momentum,
dynamic coefficient stability and p-convergence must also improve.
This package fixes the submitted Stage10I launch path and adds a genuinely
different local physical weak momentum formulation. It is NOT a production
time integrator. No actual MPI steps or actual vector-capture candidate solves
have been performed in this environment.

## 1. Why the old job exited with code 2
Original generated set.slurm runs `cd "${SLURM_SUBMIT_DIR:?}"` even though
submit_pipeline.sh supplies `sbatch --chdir=<case>`. SLURM_SUBMIT_DIR denotes
where sbatch was invoked, not the job's working directory. Locally reproduced
old prefix with a different submit directory: code 2, FATAL QH: paired prepare
incomplete. New prefix runs from --chdir and validates case name, passes all
input checksums; wrong directory is explicitly rejected. User's actual
slurm_54060434.err is still needed to confirm the observed failure was this
particular defect rather than another error. No original inputs were changed.
Slurm docs: https://slurm.schedmd.com/sbatch.html

## 2. Run
Cancel old pending jobs only if still pending and from the failed pipeline:
    scancel 54060435 54060437 54060438 54060439
Keep old output and logs. From existing research root:
    sha256sum -c Stage10I_recovery32_SHA256.txt
    unzip -n Stage10I_recovery32.zip
    bash Stage10I_recovery32/submit_recovery.sh \
      ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL \
      ORIGINAL_PHYSALIS_10B_RHS_FULL32 \
      ORIGINAL_PHYSALIS_10D_NATIVE32 \
      ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW both

The last directory MUST NOT exist. Mode `both` (default): two independent
32-rank captures (10 steps and 40000 steps); each own audit follows its capture.
Five candidate jobs depend only on the full audit, with concurrency 4 to
reserve a slot for smoke lane. Mode `full`: skip smoke, all five candidates
may execute simultaneously. Mode `smoke`: only smoke and its audit.
Mode `prepare`: prepare both, no submission; use a new root for execution.
CFD: one node, 32 MPI ranks, one CPU per rank. Offline audit/solver: one
node, 1 task x 32 CPUs (BLAS 32 threads); not 32 independent Python workers.
All jobs use default account/QOS/partition. No ccmt. Invalid dependency
cancellation enabled. Existing baseline build lock is retained for shared
Nek toolchain safety. Only genuine data dependencies retained. A failed full
capture prevents candidates; a failed smoke does not block full or candidates.
Requires existing HPC Nek environment from 9R, python3, numpy/scipy/threadpoolctl.
Check `jobs.txt`, Slurm stderr/out, qh_build.log, qh_runtime.log if a job fails.

    cat ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW/jobs.txt
    squeue -u "$USER"

After all jobs complete, with active Python environment:
    python3 Stage10I_recovery32/screen_J.py \
      --root ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW/actual_residual \
      --out ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW/screen.json

    tar -czf NEKPHYSALIS_STAGE10J_RESULTS.tar.gz ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW

If the archive is too large, include full_audit.json, smoke_audit.json if
available, jobs.txt, screen.json, actual_residual/, full/P8_G_VECTOR_40000/
tg_vector_rank*.dat and tb_rows_rank*.dat, tb_rhs_history.dat,
ne_coeff_history.dat, TG_COMPLETE, QH_COMPLETE, set.slurm, and slurm logs.
Do not rerun a successful capture solely to change the local solver.

## 3. New solver (Stage10J.py)
BDF2 frozen-history momentum residual in dimensionless length x/a, U=rho=1:
   alpha*u - div(sigma) - F = 0, alpha=1.5*a/dt.
   sigma=-p I + (nu/a)*(grad(u)+grad(u)^T).
F is captured bfx,bfy / local native mass times a, interpolated per element.
This is a candidate reconstruction of the physical forcing, not an exact
cut-domain quadrature identity or a recomputed candidate BDF/AB history.
The native same-run reconstructed load is separately audited. Do not
add convection again; AB contains it already.

Weak test: alpha*(v,u)_f + 2*kappa*(eps(v),eps(u))_f
           - (div(v),p)_f + <v,sigma_A(c)n>_sphere - (v,F)_f = 0.
n is solid->fluid; fluid outward normal is -n. Free test functions vanish on
the outer patch boundary. The azimuthal strain u_r/r is included. The pressure
constant in analytic flux is anchored to the same cage mean. Dual norm is
computed by Cholesky of the physical mass matrix on free velocity tests.
Strong divergence, interface traction-jump and analytical traction residuals
remain in all candidates. Shell velocity/gauge-free pressure matching is
optional; no wall velocity objective and no BF fitting. The coefficient
equilibrium c=E_h(u,p) is eliminated exactly in actual local response (but
manufactured tests fix known c and measure extraction error).

J1 strong E5 VP: previous Stage10I method control
J2 weak BASE no shell: structural weak test-space control
J3 weak E5 no shell: isolate extension effect
J4 weak E5 VP: overlap plus weak stress residual
J5 hybrid E5 VP: equal squared contribution of strong and weak momenta;
                the 1/sqrt(2) factors are an explicit model choice.
All use the same physical load and actual baseline, not an arbitrary weight
sweep. Default integration Q48; can set J10_Q=64 before a fresh submission.
Do not duplicate capture if evaluating quadrature independently; run
Stage10J.py with existing --capture, new --out and --order 64 on a 32-CPU
allocation. Local physical near/extraction velocity compared on held-out
common BF grid, exterior subset is PATCH-ONLY; not global exterior target.

## 4. Verified and unverified
`validation/summary.json`: five Q24 independent analytic BDF2 manufactured
solves + J4 Q48, all stationary. Known coefficients held fixed, not nonlinear
feedback validation. `verify_weak.py` computes analytic stress/traction and
constant gauge cancellation independently (not discrete A*x); Q24/32/48/64
results in validation/weak_continuum.json. Actual Stage10D raw input is
replayed by each local test. Two fresh 9R preparations 166/166 hashes, Bash
prefix cwd failure reproduced, mock sbatch dependency graph verified.
Local tests used 1 BLAS thread/process; real HPC jobs request 32 CPUs.
Local startup emitted unrelated artifact-runtime spreadsheet warning; solver
processes returned 0. No actual MPI link/run, Slurm scheduling, capture data,
actual BDF2 response, dynamic feedback, global solve or p-convergence tested
here. No new .rea/.par keys. See https://nek5000.github.io/NekDoc/appendix.html,
https://github.com/Nek5000/Nek5000/blob/master/core/plan4.f (upstream only;
actual capture patches exact archived private 9R source).

A local screen never promotes a case to production. Q48/Q64 actual response
convergence, signed native residual and matched BF metrics must be examined.
If successful, implement a globally coupled formulation with history updated
at every step and verify full 32-rank CFD and p-convergence. Do not apply a
local increment as a post-solve production overwrite.
