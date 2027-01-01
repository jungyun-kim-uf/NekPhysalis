# TrackD05 P8 — no pressure cage (A2–D2)

Research experiment requested by professor, not yet a validated production method.
Source: actual uploaded/extracted NekPhysalis_TrackD05_P8 (A/B/C/D). GitHub
main refreshed at e9d097a174f16a929122d15bcdbeecceba16c903; the archived
TrackD05 case files, not the generic GitHub baseline, are the direct parent.

| Case | Parent | Velocity cage | Non-cage interior velocity | All pressure DOFs |
|---|---|---|---|---|
| A2 | A | Uout-S1 | Rigid-body fixed | Free |
| B2 | B | Uout-S1 | Free | Free |
| C2 | C | Uin-S1 | Free | Free |
| D2 | D | Uout-S1 + Uin-S1 | Free | Free |

P=8, PN/PN-2, U6400 (160 x 40), h/a=1, Re=100, GL64 sampling,
N=4, q/a=1.5, BDF2, dt=1e-5, 100000 steps, t=1, outputs every
20000 steps, 32 MPI ranks/case, 6h walltime. All physical and solver
parameters (including GMRES/semg_xxt and tolerances) from parent unchanged.
Walltime may be insufficient. No account/QOS/partition specified.
Original physical outer boundary conditions retained.

## Implementation

- stage11_p_mode=2 (existing pressure-cage-off selector); pressure cage
  DOF count must equal zero. No Lamb pressure is imposed.
- stage23_interior_on=0, stage23_lift_on=0: all native element pressure
  rows included (6400*7*7=313600 for P8). No interior pressure history
  refill, pressure correction elimination, pressure cage lift or reimposition.
- Pressure sampling on q/a=1.5 and pressure contribution to live Lamb
  coefficient extraction retained. Velocity cage, velocity mask, and
  Helmholtz treatment exactly as parent.
- Native cdabdtp in navier1.f and actual INCOMPRN correction both apply
  original Core C velocity free mask: S=D F B^(-1) G. Pressure space
  projection is identity (except native gauge handling as applicable).
  Original physical-domain pressure gauge convention retained, no extra
  pressure pin/regularization. Native GMRES implementation unchanged.
- New runtime guards check absent pressure constraints. Geometry/projector
  audits require no pressure-cage DOFs, no removed pressure rows.
- td05_full_pressure_schur.dat records actual scaled RHS and solution of
  the masked Schur system, before pressure increment restore/rescale.
  Columns: step, native ifvcor (0/1), time, rhs mass-inverse RMS,
  Ax-b mass-inverse RMS, relative residual, max absolute dual residual,
  Euclidean norm of scaled pressure increment. First 10 steps, every
  1000 steps, last step. This is NOT the unmasked momentum equation
  residual; it diagnoses pressure equation convergence/compatibility.
- Existing S1DIV audit covers all pressure rows, not only exterior.
  Legacy cage pressure audit zero means not applicable, not exact pressure.

## Run (direct full; no smoke dependency)

Upload/extract the tar.gz in the usual HiPerGator run directory.

    tar -xzf NekPhysalis_TrackD05_P8_NoPressureCage_ABCD2.tar.gz
    cd NekPhysalis_TrackD05_P8_NoPressureCage_ABCD2
    sha256sum -c SHA256SUMS.txt
    bash submit_all.sh

Each case creates its own private core and builds independently; no change
to the existing HPC Nek source. NEK_BASE defaults to the original
/blue/bala1s/jungyun.kim/Nek5000_physalis_2d.
Do not submit duplicate jobs. A resubmission after failure should use a
fresh extraction, not manually remove lock files from a running case.

## Results

    python3 postprocess.py --strong-residual
    bash collect_results.sh

The compact results archive contains diagnostics, CSVs, build log, error
log, and tail of Slurm logs even for failed cases, without raw field
history. If requested, collect each endpoint independently:

    bash collect_results.sh --endpoint A2
    bash collect_results.sh --endpoint B2
    bash collect_results.sh --endpoint C2
    bash collect_results.sh --endpoint D2

Corrected pointwise momentum uses elementwise GL/GJ pressure recovery,
axisymmetric vector Laplacian, and actual BDF2 at t=1 with adjacent
snapshots. It is distinct from original unmasked native discrete momentum
(which requires native momentum/history/force operators, not reconstructed
field derivatives alone). Compare surface penetration/slip, Rc, corrected
strong Rm and non-cut Rm, histories, force, full pressure Schur residual.
RUN_COMPLETE.json verifies file and mask integrity, not accuracy/convergence.

## Local checks and limitations

Independent 4x2 SEM affine patch, P8, 392 pressure rows, free patch outer
boundary, two surface-membership conventions: A2 rank=360 (32 candidate
null modes), B2/C2/D2 rank=392. See local_no_pressure_rank_results.json.
This is a rank proxy, NOT a native/global proof or CFD result. A2 may
have an incompatible or nonunique pressure system because its interior
velocity DOFs remain fixed; do not hide that possibility with an
additional pressure pin. B2–D2 may still fail in practice.
No native Fortran compiler available in local environment; actual
compilation/MPI/full-run/accuracy not tested. First HPC run is experimental.
See STATIC_CHECKS.txt and source diff for implemented changes.

References: original TrackD05 source archive and Nek5000 Reference Library
(project source, pressure splitting discussion); Nek5000 official
repository https://github.com/Nek5000/Nek5000 and documentation
https://nek5000.github.io/NekDoc/. No repository writes performed.

## r1 revision (A2 fix)

v1 A2 died at step 1: the pressure solve stagnated near a 1e-2 relative residual and the run
stopped on an UZAWA convergence failure. Case A fixes every interior
velocity node, so the 68 GL pressure points inside the particle act only on
fixed velocity. Their rows of D F B^-1 G are null, so the full-GL pressure
system is singular and the RHS is not in its range.

r1 A2 keeps the pressure cage OFF (no Pin-S1, no lift) but removes those 68
interior pressure points, exactly as parent A did (stage23_interior_on =
core_d_interior_flag(), stage23_lift_on = 0). Every pressure point that acts
on a free velocity node is solved, and the correction is applied there with the
velocity mask. B2/C2/D2 are unchanged (all GL points free).

Core: td05_full_p_audit allows the interior restriction only when
core_d_interior_flag()=1. It evaluates the Schur residual on retained rows
only. verify_run.py accepts removed interior rows for A2 only.
Checksums, set.slurm core-manifest hash and CASE_META hashes were regenerated.
Local check: 12 steps each, P8, 6400 elements, 4 ranks. Not a full run.
