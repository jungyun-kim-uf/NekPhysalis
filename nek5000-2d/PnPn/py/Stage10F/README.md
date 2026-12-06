# Stage10F prototype (not production)
Python 3 + NumPy + SciPy. No Nek source or binary supplied. This package solves an exported local linearization, not CFD. Do not inject increments into 9R. All synthetic tests are algebraic only.
## Input contract
NPZ, FP64, already assembled free DOFs, common row/column ordering, pressure gauge removed, boundary/mask constraints eliminated. H(n,n) momentum tangent including implicit mass; G(n,m) pressure gradient; D(m,n) physical continuity tangent; S(m,m) pressure stabilization tangent (zero if none); U(n,k), P(m,k) total coefficient derivatives including constrained lift and residual source derivatives; E(k,n), F(k,m) extraction derivatives; T(k,k) direct coefficient derivative through prescribed nodes. Dn, Sn, Pn native continuity counterparts. rm(n), rd(m), rdn(m), rc(k) negative residuals at a common base state; beta scalar (recorded, not used by equilibrium solve). All blocks must be consistent in units, sign and gauge. Adjoint mode requires dual weak residual coordinates and consistent interface/boundary terms; replacing G alone is a sensitivity control, not validated PDE. Native and physical rows must be comparable in dimension. Use actual private source to derive/export blocks; no adapter is included because exact APIs and raw schema are unavailable. Dense solver is local only. No dynamic feedback stability claim.
## Run
python3 Stage10F/stage10f.py --self-test --mode coupled --out TEST_NEW
python3 Stage10F/stage10f.py --input actual_linearization.npz --mode coupled --out RESPONSE_NEW
python3 Stage10F/rhs_fd.py actual_fd.npz fd_report_new.json
## Slurm (only after actual export and FD validation)
mkdir -p STAGE10F_NEW
env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch Stage10F/stage10f.slurm "$(realpath Stage10F)" "$(realpath actual_linearization.npz)" "$(realpath STAGE10F_NEW)"
Four offline controls, 32 allocated cores/case, BLAS up to 32 threads; no MPI solver. Slurm not tested. No account/qos/partition. Do not submit as production cases.
## Gates
Verify actual 9R manifest, source hashes and checkpoint hashes. Export full signed PLAN4 RHS and one-step central differences in independent velocity/pressure/coefficient/history directions, with actual history arrays restored between evaluations. Separate pressure lift, BDF, AB, convection, viscous, QTL, boundary and gauge. Verify momentum and native/physical continuity with original operators. For actual CFD require independent manufactured continuous forcing and flux, raw wall slip/maxima, divergence, gauge-free pressure, traction, wall compatibility, coefficient recurrence and matched-time BF. Hold BF out of training. Do not promote any candidate from this package alone.
